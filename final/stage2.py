#!/usr/bin/env python3
# STAGE 2 (Arm F in the project history): learned lab values on stage 1's synthetic patients and lab schedule.
# Usage (console prints stages, files, yes/no and whole-dataset loss per epoch only):
#   python stage2.py prep     <prepared_dir> <fits_dir>
#   python stage2.py train    <tf|vae> <fits_dir>
#   SEED=<s> python stage2.py sample <tf|vae> <fits_dir> <stage1_dir> <values.csv>
#   python stage2.py selftest
# Real rows are cleaned like stage 1: finite value and time, exact duplicates dropped, labs seen in >= MIN_PATIENTS patients.
# Time is hours since each (patient, lab) series start, as in stage 1 and score.R: there is no shared clock.
# Values are modelled as per-lab normal scores; decoding keeps each value inside its lab's observed range and precision.
#   tf:   causal transformer over the patient's events; each value is one of 64 quantile bins (the final engine).
#   vae:  patient latent -> one latent per (patient, lab) series -> level, slope and scale; continuous-time AR(1) residual.
# Both learn the normal scores minus a per-lab fixed-effect offset (COPD, age band, gender, years, COPD x years) fitted
# on the training patients; the offset is added back when sampling.
# sample writes one valuenum per skeleton row (NA = keep stage 1's value); stage2_finish.R splices it into the lab file.
# Before decoding, series and marginals are calibrated SERIES_FIX times:
#   series_fix maps each (patient, lab) series' mean and SD onto the training patients' distributions within the same lab
#   and series-length group, then SDs match covariate-cell means; the model keeps the ordering.
#   marginal_fix re-ranks each lab's scores onto exact normal scores, so every lab's synthetic marginal matches the real
#   one; sequential samplers otherwise drift in mean.
# After decoding, path_fix calibrates each series on the raw scale: level and SD are quantile-mapped per lab and length
#   group with covariate-cell mean SDs matched, a gap-binned AR(1) recolouring matches real squared jumps, and each series' roughness is mapped; the
#   transformer then re-tunes the gap correlations once more (RETUNE). Values get PATH_JITTER reporting steps of noise,
#   then are rounded to the lab's grid.
# Env: SEED (sample), STAGE2_DEVICE (default cuda when available), STAGE2_ERROR_LOG.

import math
import os
import sys
import traceback
from types import SimpleNamespace

import numpy as np
import torch
import torch.nn.functional as F
from torch import nn

# Validated settings (2 x 50 replicates). Changing any of them voids the validation.
MIN_PATIENTS = 11
MAX_EPOCHS = 300
PATIENCE = 15
SERIES_FIX = 2                   # series_fix + marginal_fix passes
LENGTH_EDGES = (2, 4, 10, 30)    # series-length groups 1, 2-3, 4-9, 10-29, 30+
PATH_FIX = 1                     # path_fix passes
PATH_JITTER = 0.25               # reporting steps of noise before rounding
RETUNE = {"tf": 1, "vae": 0}     # post-blend correlation re-tune, per engine
GAP_EDGES = (1, 6, 24, 72, 336)  # hours: score.R's ACF gap bins [0,1) [1,6) [6,24) [24,72) [72,336) [336,inf)
MIN_PAIRS = 50                   # pairs a (lab, gap bin) needs on both sides before its correlation is tuned
RHO_PASSES = 10
BLEND_STEPS = 8
DEVICE = os.environ.get("STAGE2_DEVICE") or ("cuda" if torch.cuda.is_available() else "cpu")
COVS = ("copd", "age_band", "gender")
SPLIT_SEED = 20260507  # the train/validation patient split never depends on SEED
TRAIN_SEED = 20260507  # weight initialisation and per-epoch training noise
WINDOW = 128           # events per transformer training window
WARMUP = 20            # VAE only: epochs of KL anneal before the series latent, checkpointing and early stopping start
EPOCH_STEPS = 100      # optimizer steps per training epoch at least: small cohorts repeat passes with fresh offsets
Y_CLIP = 5.0


def ndtr(x):
    return torch.special.ndtr(torch.as_tensor(x, dtype=torch.float64)).numpy()


def ndtri(p):
    return torch.special.ndtri(torch.as_tensor(p, dtype=torch.float64)).numpy()


def by_lab(lab):
    order = np.argsort(lab, kind="stable")
    for ix in np.split(order, np.flatnonzero(np.diff(lab[order])) + 1):
        if len(ix):
            yield int(lab[ix[0]]), ix


def reporting_decimals(v):
    # Same rule as stage1.R's reporting_decimals(): first k in 0..4 at which every value is a whole number.
    for k in range(5):
        s = v * 10.0 ** k
        if np.all(np.isfinite(s)) and np.all(np.abs(s - np.round(s)) < 1e-6):
            return k
    return None


class Codec:
    """Per-lab normal-score transform: raw value <-> y through the lab's empirical mid-CDF."""

    def __init__(self, itemids, cov_levels, grid_v, grid_p, decimals):
        self.itemids, self.cov_levels, self.grid_v, self.grid_p, self.decimals = itemids, cov_levels, grid_v, grid_p, decimals

    @classmethod
    def fit(cls, itemids, cov_levels, values_by_lab, decimals):
        grid_v, grid_p = [], []
        for v in values_by_lab:
            u, c = np.unique(np.asarray(v, np.float64), return_counts=True)
            cum = np.cumsum(c)
            grid_v.append(u)
            grid_p.append((cum - c / 2) / cum[-1])
        return cls(itemids, cov_levels, grid_v, grid_p, decimals)

    def encode(self, lab, value):
        y = np.zeros(len(value), np.float32)
        for l, ix in by_lab(lab):
            y[ix] = ndtri(np.interp(value[ix], self.grid_v[l], self.grid_p[l]))
        return y

    def decode(self, lab, y):
        out = np.zeros(len(y), np.float64)
        for l, ix in by_lab(lab):
            v = np.interp(ndtr(y[ix]), self.grid_p[l], self.grid_v[l])  # interp clamps to the observed min and max
            out[ix] = v if self.decimals[l] is None else np.round(v, self.decimals[l])
        return out

    def snap(self, lab, value, jitter=0.0, seed=0):
        """Optional jitter (in reporting steps), then clip to each lab's observed range and round to its grid."""
        noise = np.random.default_rng(seed).normal(size=len(value))  # one draw per event, in event order
        out = np.asarray(value, np.float64).copy()
        for l, ix in by_lab(lab):
            d = self.decimals[l]
            v = out[ix] + (jitter * 10.0 ** -d * noise[ix] if d is not None and jitter else 0.0)
            v = np.clip(v, self.grid_v[l][0], self.grid_v[l][-1])
            out[ix] = v if d is None else np.round(v, d)  # never round(v / step) * step: float residue
        return out


def make_events(pid, lab, hours, cov, row, n_labs, y=None):
    """Events in generation order (patient, hours, lab). pid is a non-decreasing patient code starting at 0."""
    n = len(pid)
    if not n:
        raise ValueError("No modelled events")
    key = pid.astype(np.int64) * n_labs + lab
    order = np.argsort(key, kind="stable")          # groups each (patient, lab) series, keeping its time order
    same = key[order][1:] == key[order][:-1]
    prev = np.full(n, -1, np.int64)                 # previous event of the same series, -1 for the first
    prev[order[1:][same]] = order[:-1][same]
    nxt = np.full(n, -1, np.int64)                  # next event of the same series, -1 for the last (prep.pt layout)
    nxt[order[:-1][same]] = order[1:][same]
    start = np.r_[True, ~same]
    rank = np.zeros(n, np.int64)                    # position within the series
    rank[order] = np.arange(n) - np.maximum.accumulate(np.where(start, np.arange(n), 0))
    hours = np.asarray(hours, np.float64)
    gap = np.where(prev >= 0, hours - hours[np.maximum(prev, 0)], 0.0).clip(min=0)
    return SimpleNamespace(cov=cov, ptr=np.searchsorted(pid, np.arange(int(pid[-1]) + 2)), lab=lab.astype(np.int64),
                           hours=hours.astype(np.float32), gap=gap.astype(np.float32), prev=prev, rank=rank, order=order,
                           row=row, y=y, n_labs=n_labs, nxt=nxt)


def take(ev, patients):
    idx = np.concatenate([np.arange(ev.ptr[p], ev.ptr[p + 1]) for p in patients])
    pid = np.repeat(np.arange(len(patients)), ev.ptr[patients + 1] - ev.ptr[patients])
    return make_events(pid, ev.lab[idx], ev.hours[idx], ev.cov[patients], ev.row[idx], ev.n_labs,
                       None if ev.y is None else ev.y[idx])


def features(ev):
    """Per-event training features. History features use earlier events of the same (patient, lab) series only."""
    y, n = ev.y, len(ev.y)
    ys = y[ev.order].astype(np.float64)
    c = np.cumsum(ys) - ys
    series_start = np.maximum.accumulate(np.where(ev.rank[ev.order] == 0, np.arange(n), 0))
    run_sum = np.zeros(n)
    run_sum[ev.order] = c - c[series_start]         # sum of the series' earlier values
    pid = np.repeat(np.arange(len(ev.ptr) - 1), np.diff(ev.ptr))
    has_last = np.r_[False, pid[1:] == pid[:-1]]    # the patient's previous event, whatever its lab
    return dict(lab=ev.lab, hours=ev.hours, gap=ev.gap, first=ev.prev < 0, y=y,
                prev_y=np.where(ev.prev >= 0, y[np.maximum(ev.prev, 0)], 0), run_sum=run_sum, run_n=ev.rank,
                last_lab=np.where(has_last, np.r_[0, ev.lab[:-1]], ev.n_labs), last_y=np.where(has_last, np.r_[0, y[:-1]], 0))


def collate(ev, f, groups):
    """Pad event-index groups to [B, E] CPU tensors."""
    B, E = len(groups), max(len(g) for g in groups)
    idx = np.zeros((B, E), np.int64)
    mask = np.zeros((B, E), bool)
    for i, g in enumerate(groups):
        idx[i, :len(g)] = g
        mask[i, :len(g)] = True
    b = {k: v[idx] for k, v in f.items()}
    b["run_mean"] = b.pop("run_sum") / np.maximum(b["run_n"], 1)
    b["mask"] = mask
    ints = ("lab", "last_lab")
    out = {k: torch.as_tensor(v if v.dtype == bool or k in ints else v.astype(np.float32)) for k, v in b.items()}
    out["cov"] = torch.as_tensor(ev.cov[np.searchsorted(ev.ptr, idx[:, 0], side="right") - 1])
    return out


def window_groups(ev, rng):
    """Consecutive WINDOW-event chunks per patient. A training rng shifts each patient's first boundary."""
    groups = []
    for p in range(len(ev.ptr) - 1):
        a, z = ev.ptr[p], ev.ptr[p + 1]
        first = int(rng.integers(1, WINDOW + 1)) if rng is not None else WINDOW
        groups += np.split(np.arange(a, z), np.arange(first, z - a, WINDOW))
    return groups


def window_batches(ev, f, rng, size=64):
    groups = window_groups(ev, rng)
    if rng is not None:
        groups = [groups[i] for i in rng.permutation(len(groups))]
    for i in range(0, len(groups), size):
        yield collate(ev, f, groups[i:i + size])


def patient_batches(ev, f, rng, size=32, max_events=2048):
    pats = np.arange(len(ev.ptr) - 1)
    if rng is not None:
        pats = rng.permutation(pats)
    sub = rng if rng is not None else np.random.default_rng(SPLIT_SEED)
    for i in range(0, len(pats), size):
        groups = []
        for p in pats[i:i + size]:
            g = np.arange(ev.ptr[p], ev.ptr[p + 1])
            groups.append(np.sort(sub.choice(g, max_events, replace=False)) if len(g) > max_events else g)
        b = collate(ev, f, groups)
        b["n_events"] = torch.as_tensor(np.diff(ev.ptr)[pats[i:i + size]].astype(np.float32))
        yield b


class SeriesState:
    """While sampling: last value, sum and count of the values generated so far in each (patient, lab) series."""

    def __init__(self, n_pat, n_labs, device):
        self.last, self.sum, self.n = (torch.zeros(n_pat, n_labs, device=device) for _ in range(3))

    def read(self, pat, lab):
        n = self.n[pat, lab]
        return self.last[pat, lab], self.sum[pat, lab] / n.clamp(min=1), n

    def write(self, pat, lab, y):  # (pat, lab) pairs must be unique within one call
        self.last[pat, lab] = y
        self.sum[pat, lab] += y
        self.n[pat, lab] += 1


def tensors(ev, dev):
    return SimpleNamespace(lab=torch.as_tensor(ev.lab, device=dev), hours=torch.as_tensor(ev.hours, device=dev),
                           gap=torch.as_tensor(ev.gap, device=dev), first=torch.as_tensor(ev.prev < 0, device=dev),
                           cov=torch.as_tensor(ev.cov, device=dev))


class Embed(nn.Module):
    def __init__(self, n_labs, n_cov, d):
        super().__init__()
        self.lab = nn.Embedding(n_labs, d)
        self.cov = nn.ModuleList(nn.Embedding(n, d) for n in n_cov)

    def covs(self, cov):
        return sum(e(cov[:, i]) for i, e in enumerate(self.cov))


class VAE(nn.Module):
    """Hierarchical VAE: patient latent z -> one latent w per (patient, lab) series -> level, slope per year and scale.
    Residuals follow a continuous-time AR(1)."""

    def __init__(self, n_labs, n_cov, Z=16, D=32, H=128, WARM=WARMUP):
        super().__init__()
        Z, D, H = self.Z, self.D, self.H = int(Z), int(D), int(H)
        self.WARM = int(WARM)
        self.n_labs = n_labs
        self.emb = Embed(n_labs, n_cov, D)
        self.enc = nn.Sequential(nn.Linear(2 * D + 3, H), nn.ReLU(), nn.Linear(H, H), nn.ReLU())
        self.post = nn.Sequential(nn.Linear(2 * n_labs + D + 1, H), nn.ReLU(), nn.Linear(H, 2 * Z))  # q(z | per-lab means)
        self.post_w = nn.Sequential(nn.Linear(H + Z + 2 * D + 2, H), nn.ReLU(), nn.Linear(H, 2))  # q(w | series, z)
        self.dec = nn.Sequential(nn.Linear(Z + 2 * D + 1, H), nn.ReLU(), nn.Linear(H, H), nn.ReLU(), nn.Linear(H, 3))
        self.a_logit = nn.Parameter(torch.zeros(n_labs))                    # residual correlation at zero gap
        self.log_ell = nn.Parameter(torch.full((n_labs,), math.log(24.0)))  # residual range in hours

    def series(self, z, w, c, lab, hours, gap, first):
        """Mean at each event, mean at the series' previous event, innovation sd and residual correlation."""
        m0, slope, s = self.dec(torch.cat([z, c, self.emb.lab(lab), w[..., None]], -1)).unbind(-1)
        rho = torch.sigmoid(self.a_logit)[lab] * torch.exp(-gap / self.log_ell.exp()[lab])
        rho = torch.where(first, torch.zeros_like(rho), rho)
        sd = (F.softplus(s) + 1e-3) * torch.sqrt((1 - rho ** 2).clamp(min=1e-4))
        return m0 + slope * hours / 8766, m0 + slope * (hours - gap) / 8766, sd, rho

    def batches(self, ev, f, rng):
        return patient_batches(ev, f, rng)

    def loss(self, b, epoch):
        lab, mf, (B, E), dev = b["lab"], b["mask"].float(), b["mask"].shape, b["lab"].device
        c = self.emb.covs(b["cov"])
        ce, le = c[:, None].expand(-1, E, -1), self.emb.lab(lab)
        x = torch.cat([le, ce, b["y"][..., None], torch.log1p(b["hours"])[..., None], b["first"].float()[..., None]], -1)
        h = self.enc(x) * mf[..., None]
        # Per (patient, lab) series: event count, mean value and pooled event features.
        ix = lab[..., None].expand(-1, -1, self.H)
        cnt = torch.zeros(B, self.n_labs, device=dev).scatter_add_(1, lab, mf)
        pool = torch.zeros(B, self.n_labs, self.H, device=dev).scatter_add_(1, ix, h) / cnt.clamp(min=1)[..., None]
        ybar = torch.zeros(B, self.n_labs, device=dev).scatter_add_(1, lab, b["y"] * mf) / cnt.clamp(min=1)
        mu, logvar = self.post(torch.cat([ybar, (cnt > 0).float(), c, torch.log1p(b["n_events"])[:, None]], -1)).chunk(2, -1)
        logvar = logvar.clamp(-10, 5)
        z = mu + torch.randn_like(mu) * (0.5 * logvar).exp()
        ze = z[:, None].expand(-1, E, -1)
        n_s = cnt.gather(1, lab).clamp(min=1)
        mu_w, lv_w = self.post_w(torch.cat([pool.gather(1, ix), ze, ce, le, ybar.gather(1, lab)[..., None],
                                            torch.log1p(n_s)[..., None]], -1)).unbind(-1)
        lv_w = lv_w.clamp(-10, 5)
        on = float(epoch > WARMUP)  # the series latent switches on after warm-up, so z first learns what a patient's labs share
        w = on * (mu_w + torch.randn(B, self.n_labs, device=dev).gather(1, lab) * (0.5 * lv_w).exp())  # one draw per series
        mean, mean_prev, sd, rho = self.series(ze, w, ce, lab, b["hours"], b["gap"], b["first"])
        nll = 0.5 * ((b["y"] - mean - rho * (b["prev_y"] - mean_prev)) / sd) ** 2 + sd.log() + 0.5 * math.log(2 * math.pi)
        rec = (nll * mf).sum(1) * b["n_events"] / mf.sum(1)  # a subsampled patient stands for all of its events
        kl = 0.5 * (mu ** 2 + logvar.exp() - 1 - logvar).sum(1)
        kl_w = (0.5 * (mu_w ** 2 + lv_w.exp() - 1 - lv_w) * mf / n_s).sum(1)                    # each series counted once
        return (rec + min(1.0, epoch / WARMUP) * kl + on * kl_w).sum() / b["n_events"].sum()

    @torch.no_grad()
    def sample(self, ev, seed):
        dev = self.a_logit.device
        g = torch.Generator(dev).manual_seed(seed)
        t, n, n_pat = tensors(ev, dev), len(ev.lab), len(ev.ptr) - 1
        pid = torch.as_tensor(np.repeat(np.arange(n_pat), np.diff(ev.ptr)), device=dev)
        z = torch.randn(n_pat, self.Z, generator=g, device=dev)
        w = torch.randn(n_pat, self.n_labs, generator=g, device=dev)
        c = self.emb.covs(t.cov)
        mean, sd, rho = (torch.empty(n, device=dev) for _ in range(3))
        for i in range(0, n, 500_000):
            s = slice(i, i + 500_000)
            mean[s], _, sd[s], rho[s] = self.series(z[pid[s]], w[pid[s], t.lab[s]], c[pid[s]], t.lab[s], t.hours[s],
                                                    t.gap[s], t.first[s])
        r = sd * torch.randn(n, generator=g, device=dev)   # innovations; the carried residual is added in series order
        by_rank = np.argsort(ev.rank, kind="stable")
        prev = torch.as_tensor(ev.prev, device=dev)
        for ix in np.split(by_rank, np.searchsorted(ev.rank[by_rank], np.arange(1, ev.rank.max() + 1)))[1:]:
            ix = torch.as_tensor(ix, device=dev)
            r[ix] += rho[ix] * r[prev[ix]]
        return (mean + r).clamp(-Y_CLIP, Y_CLIP).cpu().numpy()


class TF(nn.Module):
    """Causal transformer over a patient's events in generation order; each value is one of K quantile bins."""
    CHUNK = 1024

    def __init__(self, n_labs, n_cov, D=96, layers=2, K=64, CTX=64, dropout=0.1):
        super().__init__()
        D, self.K, self.CTX = self.D, _, _ = int(D), int(K), int(CTX)
        self.emb = Embed(n_labs, n_cov, D)
        self.last_lab = nn.Embedding(n_labs + 1, D)  # lab of the patient's previous event; n_labs = none
        self.num = nn.Linear(7, D)
        layer = nn.TransformerEncoderLayer(D, 4, 2 * D, dropout=float(dropout), batch_first=True, norm_first=True)
        self.net = nn.TransformerEncoder(layer, int(layers), enable_nested_tensor=False)
        self.head = nn.Linear(D, self.K)

    def token(self, c, lab, hours, gap, first, prev_y, run_mean, run_n, last_lab, last_y):
        num = torch.stack([torch.log1p(hours), torch.log1p(gap), first.float(), prev_y, run_mean, torch.log1p(run_n), last_y], -1)
        return self.emb.lab(lab) + self.last_lab(last_lab) + self.num(num) + c

    def batches(self, ev, f, rng):
        return window_batches(ev, f, rng)

    def loss(self, b, epoch):
        x = self.token(self.emb.covs(b["cov"])[:, None], b["lab"], b["hours"], b["gap"], b["first"], b["prev_y"],
                       b["run_mean"], b["run_n"], b["last_lab"], b["last_y"])
        causal = torch.ones(x.shape[1], x.shape[1], dtype=torch.bool, device=x.device).triu(1)
        h = self.net(x, mask=causal, src_key_padding_mask=~b["mask"])
        target = (torch.special.ndtr(b["y"]) * self.K).long().clamp(0, self.K - 1)
        # minus log K: negative log density on the uniform scale, so validation losses compare across bin counts
        return F.cross_entropy(self.head(h)[b["mask"]], target[b["mask"]]) - math.log(self.K)

    @torch.no_grad()
    def sample(self, ev, seed):
        dev = self.head.weight.device
        g = torch.Generator(dev).manual_seed(seed)
        t, lens, CTX = tensors(ev, dev), np.diff(ev.ptr), self.CTX
        order = np.argsort(-lens, kind="stable")     # longest first, so the active patients are always a prefix
        out = torch.zeros(len(ev.lab), device=dev)
        causal = torch.ones(CTX, CTX, dtype=torch.bool, device=dev).triu(1)
        for c0 in range(0, len(order), self.CHUNK):
            pats = order[c0:c0 + self.CHUNK]
            ln, nb = lens[pats], len(pats)
            start = torch.as_tensor(ev.ptr[pats], device=dev)
            c = self.emb.covs(t.cov[torch.as_tensor(pats, device=dev)])
            st, ar = SeriesState(nb, ev.n_labs, dev), torch.arange(nb, device=dev)
            # shortcut: context is the last 64 events, recomputed every step; add a KV cache if sampling is too slow.
            buf, pos = torch.zeros(nb, 2 * CTX, self.D, device=dev), 0
            last_lab, last_y = torch.full((nb,), ev.n_labs, device=dev), torch.zeros(nb, device=dev)
            for j in range(int(ln[0])):
                act = int(np.searchsorted(-ln, -j, side="left"))  # patients with more than j events
                e = start[:act] + j
                lab = t.lab[e]
                tok = self.token(c[:act], lab, t.hours[e], t.gap[e], t.first[e], *st.read(ar[:act], lab), last_lab[:act], last_y[:act])
                if pos == 2 * CTX:                   # buffer full: keep the last CTX - 1 tokens
                    buf[:, :CTX - 1] = buf[:, CTX + 1:].clone()
                    pos = CTX - 1
                buf[:act, pos] = tok
                x = buf[:act, max(0, pos - CTX + 1):pos + 1]
                h = self.net(x, mask=causal[:x.shape[1], :x.shape[1]])[:, -1]
                k = torch.multinomial(F.softmax(self.head(h), -1), 1, generator=g).squeeze(1)
                u = (k + torch.rand(act, generator=g, device=dev)) / self.K
                y = torch.special.ndtri(u.clamp(1e-6, 1 - 1e-6))
                out[e] = y
                st.write(ar[:act], lab, y)
                last_lab[:act], last_y[:act] = lab, y
                pos += 1
        return out.clamp(-Y_CLIP, Y_CLIP).cpu().numpy()


MODELS = {"vae": VAE, "tf": TF}


def epoch_loss(model, ev, f, rng, epoch, opt=None, min_steps=1):
    total = n = 0.0
    steps = 0
    while steps < min_steps:                        # whole passes over the patients until the step budget is met
        for b in model.batches(ev, f, rng):
            b = {k: v.to(DEVICE) for k, v in b.items()}
            loss = model.loss(b, epoch)
            if opt is not None:
                opt.zero_grad()
                loss.backward()
                nn.utils.clip_grad_norm_(model.parameters(), 1.0)
                opt.step()
            w = float(b["mask"].sum())
            total += loss.item() * w
            n += w
            steps += 1
    return total / n


def fit(model, tr, va, max_epochs=MAX_EPOCHS, patience=PATIENCE, warmup=None, steps=EPOCH_STEPS, log=print,
        lr=1e-3, weight_decay=1e-2, report=None):
    """Train with early stopping on held-out patients. Returns (epoch, train, val) rows and whether it stopped early.
    report(epoch, val, best) is called after every epoch; best stays inf until warm-up ends."""
    warmup = getattr(model, "WARM", 1) if warmup is None else warmup
    ftr, fva = features(tr), features(va)
    opt = torch.optim.AdamW(model.parameters(), lr=lr, weight_decay=weight_decay)
    best, bad, state, rows = math.inf, 0, None, []
    for epoch in range(1, max_epochs + 1):
        model.train()
        torch.manual_seed(TRAIN_SEED * 1000 + epoch)
        train = epoch_loss(model, tr, ftr, np.random.default_rng(TRAIN_SEED + epoch), epoch, opt, steps)
        model.eval()
        torch.manual_seed(SPLIT_SEED)               # same validation noise every epoch
        with torch.no_grad():
            val = epoch_loss(model, va, fva, None, 10 ** 9)
        if not math.isfinite(train + val):
            raise FloatingPointError("non-finite loss")
        rows.append((epoch, train, val))
        log(f"epoch {epoch} train {train:.4f} val {val:.4f}")
        if epoch >= warmup:
            if val < best - 1e-4:
                best, bad = val, 0
                state = {k: v.detach().cpu().clone() for k, v in model.state_dict().items()}
            else:
                bad += 1
        if report is not None:
            report(epoch, val, best)
        if bad >= patience:
            break
    model.load_state_dict(state)
    return rows, bad >= patience


def read_csv(path, cols):
    import pandas as pd
    return pd.read_csv(path, usecols=cols, dtype=str, keep_default_na=False, na_values=["", "NA"])


def clean_covs(df):
    """copd through common.R's yes_no(); the other covariates through clean_chr()."""
    out = []
    for v in COVS:
        s = df[v].astype(object)
        low = s.astype(str).str.strip().str.lower()
        s = s.where(~(s.isna() | low.isin(["", "na", "nan", "null"])), "Unknown").astype(str)
        if v == "copd":
            s = s.str.lower().map(lambda x: "Yes" if x in ("yes", "y", "1", "true", "t")
                                  else "No" if x in ("no", "n", "0", "false", "f") else "Unknown")
        out.append(s)
    return out


def load_real(events_csv, patients_csv):
    """Stage 1's cleaning (stage1.R main(): pt, num_ev, ded_ev, items$eligible)."""
    import pandas as pd
    pt = read_csv(patients_csv, ["patient_id", *COVS]).drop_duplicates("patient_id")
    for v, col in zip(COVS, clean_covs(pt)):
        pt[v] = col
    ev = read_csv(events_csv, ["patient_id", "event_id", "itemid", "charttime", "valuenum"])
    ev = ev[ev["patient_id"].isin(pt["patient_id"])].copy()
    ev["value"] = pd.to_numeric(ev["valuenum"], errors="coerce")
    when = pd.to_datetime(ev["charttime"], utc=True, errors="coerce")
    ev["t"] = (when - pd.Timestamp(0, tz="UTC")).dt.total_seconds() / 3600
    num = ev[np.isfinite(ev["value"]) & np.isfinite(ev["t"])]
    stats = num.groupby("itemid").agg(n_patients=("patient_id", "nunique"), sd=("value", "std"))
    itemids = sorted(stats.index[(stats["n_patients"] >= MIN_PATIENTS) & np.isfinite(stats["sd"]) & (stats["sd"] > 0)])
    if not itemids:
        raise ValueError("No numeric labs")
    by_item = num.groupby("itemid")["value"]
    decimals = [reporting_decimals(by_item.get_group(i).to_numpy()) for i in itemids]
    ded = num.drop_duplicates(["patient_id", "itemid", "charttime", "value"])
    ded = ded[ded["itemid"].isin(itemids)].sort_values(["patient_id", "itemid", "t", "event_id"], kind="stable")
    ded["hours"] = ded["t"] - ded.groupby(["patient_id", "itemid"])["t"].transform("min")
    ded = ded.sort_values(["patient_id", "hours", "itemid"], kind="stable")  # generation order, as stage 1 writes it
    lab = pd.Categorical(ded["itemid"], categories=itemids).codes.astype(np.int64)
    pids, pid = np.unique(ded["patient_id"].to_numpy(), return_inverse=True)
    value = ded["value"].to_numpy()
    cov_levels = [sorted(pt[v].unique()) for v in COVS]
    ptc = pt.set_index("patient_id").loc[pids]
    cov = np.stack([pd.Categorical(ptc[v], categories=l).codes for v, l in zip(COVS, cov_levels)], 1).astype(np.int64)
    codec = Codec.fit(itemids, cov_levels, [value[lab == l] for l in range(len(itemids))], decimals)
    return codec, make_events(pid, lab, ded["hours"].to_numpy(), cov, np.arange(len(pid)), len(itemids), codec.encode(lab, value))


def load_skeleton(path, codec):
    """Modelled rows of a stage-1 lab file: a lab the codec knows, a finite stage-1 value and a finite series time."""
    import pandas as pd
    # shortcut: reads every needed column as strings (about 2 GB for 4.3M rows); switch to typed columns if memory binds.
    df = read_csv(path, ["synthetic_patient_id", "synthetic_lab_index", "itemid", "valuenum", "hours_since_series_start", *COVS])
    n_rows = len(df)
    df["row"] = np.arange(n_rows)
    df["hours"] = pd.to_numeric(df["hours_since_series_start"], errors="coerce")
    keep = df["itemid"].isin(codec.itemids) & np.isfinite(pd.to_numeric(df["valuenum"], errors="coerce")) & np.isfinite(df["hours"])
    df = df[keep].copy()
    if not len(df):
        raise ValueError("No modelled rows")
    df["index"] = pd.to_numeric(df["synthetic_lab_index"])
    df = df.sort_values(["synthetic_patient_id", "index"], kind="stable")
    _, head, pid = np.unique(df["synthetic_patient_id"].to_numpy(), return_index=True, return_inverse=True)
    cov = np.stack([pd.Categorical(col, categories=l).codes
                    for col, l in zip(clean_covs(df.iloc[head]), codec.cov_levels)], 1).astype(np.int64)
    if (cov < 0).any():
        raise ValueError("Unseen covariate level")
    lab = pd.Categorical(df["itemid"], categories=codec.itemids).codes.astype(np.int64)
    return make_events(pid, lab, df["hours"].to_numpy(), cov, df["row"].to_numpy(), len(codec.itemids)), n_rows


def offset_design(ev, n_cov):
    """Fixed-effect design per event: intercept, covariate dummies (first level = reference), years, COPD x years.
    Years are hours since series start / 8766, as in the utility harness's slope model."""
    pid = np.repeat(np.arange(len(ev.ptr) - 1), np.diff(ev.ptr))
    cov, yrs = ev.cov[pid], ev.hours.astype(np.float64)[:, None] / 8766
    dummies = [(cov[:, j][:, None] == np.arange(1, n)[None]).astype(np.float64) for j, n in enumerate(n_cov)]
    return np.hstack([np.ones((len(pid), 1)), *dummies, yrs, dummies[0] * yrs])  # COVS[0] is copd


def fit_offset(ev, n_cov, ridge=1.0):
    """Per-lab ridge regression of the normal scores on offset_design; the intercept is not penalised.
    A lab absent from ev keeps a zero row, i.e. no offset."""
    X = offset_design(ev, n_cov)
    pen = np.full(X.shape[1], ridge)
    pen[0] = 0.0
    beta = np.zeros((ev.n_labs, X.shape[1]))
    for l, ix in by_lab(ev.lab):
        A = X[ix]
        beta[l] = np.linalg.solve(A.T @ A + np.diag(pen), A.T @ ev.y[ix].astype(np.float64))
    return beta


def offset_of(ev, n_cov, beta):
    return np.einsum("ij,ij->i", offset_design(ev, n_cov), beta[ev.lab]).astype(np.float32)


def offset_beta(p, codec):
    """Offset fitted on the training patients only, so validation loss stays honest and train/sample agree."""
    return fit_offset(take(SimpleNamespace(**p["events"]), p["train"]), [len(l) for l in codec.cov_levels])


def series_summary(ev, y):
    """Per (patient, lab) series: every event's series index, then the series' lab, length, mean and SD (0 for one value)."""
    pid = np.repeat(np.arange(len(ev.ptr) - 1), np.diff(ev.ptr))
    _, first, sid, n = np.unique(pid * ev.n_labs + ev.lab, return_index=True, return_inverse=True, return_counts=True)
    mean = np.bincount(sid, y, len(n)) / n
    sd = np.sqrt(np.bincount(sid, (y - mean[sid]) ** 2, len(n)) / np.maximum(n - 1, 1))
    return sid, ev.lab[first], n, mean, sd


def series_cell(ev):
    """Covariate cell (copd, age_band, gender codes) of each (patient, lab) series, in series_summary's order."""
    pid = np.repeat(np.arange(len(ev.ptr) - 1), np.diff(ev.ptr))
    _, first = np.unique(pid * ev.n_labs + ev.lab, return_index=True)
    c = np.asarray(ev.cov)[pid[first]]
    return c[:, 0] * 10000 + c[:, 1] * 100 + c[:, 2]


def quantile_map(x, ref):
    """Give each x the ref quantile at its rank (ties broken by position)."""
    ranks = np.argsort(np.argsort(x, kind="stable"), kind="stable")
    ref = np.sort(ref)
    return np.interp((ranks + 0.5) / len(x), (np.arange(len(ref)) + 0.5) / len(ref), ref)


def index_groups(keys):
    """{key: indices} for an integer key array."""
    if not len(keys):
        return {}
    order = np.argsort(keys, kind="stable")
    return {int(keys[ix[0]]): ix for ix in np.split(order, np.flatnonzero(np.diff(keys[order])) + 1)}


def cell_map(lab, n, x, r_lab, r_n, r_x, multi=False):
    """Quantile-map x (one value per series) onto the reference series of the same lab and series-length group.
    A cell with too few reference series pools the lab's single- or multi-value series; still too few, x is kept.
    multi=True leaves single-value series unchanged."""
    G = len(LENGTH_EDGES) + 1
    grp, r_grp = np.searchsorted(LENGTH_EDGES, n, side="right"), np.searchsorted(LENGTH_EDGES, r_n, side="right")
    r_cell, r_multi = index_groups(r_lab * G + r_grp), index_groups(r_lab * 2 + (r_n >= 2))
    out = np.asarray(x, np.float64).copy()
    for key, cell in index_groups(lab * G + grp).items():
        l, g = divmod(key, G)
        if multi and g == 0:
            continue
        pool = r_cell.get(key, ())
        if len(pool) < MIN_PATIENTS:                 # too few real series of this length: pool the lab's series
            pool = r_multi.get(l * 2 + int(g > 0), ())
            if len(pool) < MIN_PATIENTS:
                continue
        out[cell] = quantile_map(out[cell], r_x[pool])
    return out


def cov_scale(cell, lab, n, x, r_cell, r_lab, r_n, r_x):
    """Rescale each multi-value series' x so its (lab, covariate cell) mean matches the reference series' mean.
    Cells with fewer than MIN_PATIENTS reference multi-value series, or a non-positive mean on either side, are kept."""
    out = np.asarray(x, np.float64).copy()
    C = max(np.max(cell, initial=0), np.max(r_cell, initial=0)) + 1
    ix, r_ix = np.flatnonzero(n >= 2), np.flatnonzero(r_n >= 2)
    pools = index_groups(r_lab[r_ix] * C + r_cell[r_ix])
    for key, group in index_groups(lab[ix] * C + cell[ix]).items():
        pool = pools.get(key, ())
        if len(pool) < MIN_PATIENTS:
            continue
        rows = ix[group]
        mean, r_mean = np.mean(out[rows]), np.mean(r_x[r_ix[pool]])
        if np.isfinite(mean) and np.isfinite(r_mean) and mean > 0 and r_mean > 0:
            out[rows] *= r_mean / mean
    return out


def series_fix(ev, y, ref):
    """Map series means and SDs by lab and length, then match covariate-cell mean SDs while keeping series shapes."""
    sid, lab, n, mean, sd = series_summary(ev, y)
    r_lab, r_n, r_mean, r_sd, r_cell = ref
    new_mean = cell_map(lab, n, mean, r_lab, r_n, r_mean)
    target = cov_scale(series_cell(ev), lab, n, cell_map(lab, n, sd, r_lab, r_n, r_sd, multi=True),
                       r_cell, r_lab, r_n, r_sd)
    scale = np.where(sd > 0, target / np.where(sd > 0, sd, 1), 1.0)
    return new_mean[sid] + scale[sid] * (y - mean[sid])


def lab_scale(lab, raw, n_labs):
    """Per-lab mean and SD of raw values; SD 1 where it is not finite or not positive."""
    cnt = np.bincount(lab, minlength=n_labs)
    mu = np.bincount(lab, raw, n_labs) / np.maximum(cnt, 1)
    sd = np.sqrt(np.bincount(lab, (raw - mu[lab]) ** 2, n_labs) / np.maximum(cnt - 1, 1))
    return mu, np.where(np.isfinite(sd) & (sd > 0), sd, 1.0)


def gap_bin(ev, has):
    return np.searchsorted(GAP_EDGES, ev.gap[has], side="right")


def pair_stats(ev, z):
    """Mean squared jump and pair count per (lab, gap bin), over consecutive values of each series."""
    has = ev.prev >= 0
    key = ev.lab[has] * 6 + gap_bin(ev, has)
    cnt = np.bincount(key, minlength=ev.n_labs * 6)
    tot = np.bincount(key, (z[has] - z[ev.prev[has]]) ** 2, ev.n_labs * 6)
    return (tot / np.maximum(cnt, 1)).reshape(ev.n_labs, 6), cnt.reshape(ev.n_labs, 6)


def series_roughness(ev, sid, n, z):
    """Mean absolute successive difference per series (0 for one value)."""
    has = ev.prev >= 0
    return np.bincount(sid[has], np.abs(z[has] - z[ev.prev[has]]), len(n)) / np.maximum(n - 1, 1)


def path_reference(ev, z):
    """Real training series on the lab-standardised raw scale: per-series level, SD and roughness, per-(lab, gap bin)
    squared jumps, and each lab's mean within-series variance."""
    sid, lab, n, mean, sd = series_summary(ev, z)
    sq, pairs = pair_stats(ev, z)
    multi = n >= 2
    within = np.bincount(lab[multi], sd[multi] ** 2, ev.n_labs) / np.maximum(np.bincount(lab[multi], minlength=ev.n_labs), 1)
    return SimpleNamespace(lab=lab, n=n, mean=mean, sd=sd, rough=series_roughness(ev, sid, n, z), sq=sq, pairs=pairs,
                           within=within, cell=series_cell(ev))


def recolor(ev, u, rho):
    """AR(1) filter along each series: x_k = r x_{k-1} + sqrt(1 - r^2) u_k, with r from the (lab, gap bin) table."""
    has = ev.prev >= 0
    r = np.zeros(len(u))
    r[has] = rho[ev.lab[has], gap_bin(ev, has)]
    x = np.asarray(u, np.float64).copy()
    for k, ix in sorted(index_groups(ev.rank).items()):
        if k:
            x[ix] = r[ix] * x[ev.prev[ix]] + np.sqrt(1 - r[ix] ** 2) * u[ix]
    return x


def path_fix(ev, z, ref, retune=0):
    """Map levels and covariate-conditional SDs onto ref, recolour gap-bin jumps, then blend roughness and optionally retune."""
    sid, lab, n, mean, sd = series_summary(ev, z)
    m_t = cell_map(lab, n, mean, ref.lab, ref.n, ref.mean)
    s_t = cov_scale(series_cell(ev), lab, n, cell_map(lab, n, sd, ref.lab, ref.n, ref.sd, multi=True),
                    ref.cell, ref.lab, ref.n, ref.sd)

    def std(x):
        mx = np.bincount(sid, x, len(n)) / n
        sx = np.sqrt(np.bincount(sid, (x - mx[sid]) ** 2, len(n)) / np.maximum(n - 1, 1))
        good = (n >= 2) & (sx > 0)
        return np.where(good[sid], (x - mx[sid]) / np.where(good, sx, 1)[sid], 0.0)

    def build(x):
        return m_t[sid] + s_t[sid] * std(x)

    u = std(z)
    ok = (ref.pairs > 0) & (ref.within[:, None] > 0)
    rho = np.where(ok, np.clip(1 - ref.sq / (2 * np.where(ref.within > 0, ref.within, 1)[:, None]), 0, .99), 0.0)
    for _ in range(RHO_PASSES):
        cur, cnt = pair_stats(ev, build(recolor(ev, u, rho)))
        tune = (cnt >= MIN_PAIRS) & (ref.pairs >= MIN_PAIRS) & (cur > 0)
        rho = np.where(tune, 1 - (1 - rho) * np.clip(ref.sq / np.where(cur > 0, cur, 1), .5, 2), rho)
        rho = np.clip(rho, -.9, .999)
    x0 = std(recolor(ev, u, rho))
    rough0 = series_roughness(ev, sid, n, m_t[sid] + s_t[sid] * x0)
    target = cell_map(lab, n, rough0, ref.lab, ref.n, ref.rough, multi=True)

    def blend(a, x):
        return build((1 - a[sid]) * x + a[sid] * u)

    def fit_blend(x):
        """Per-series weight on u, by bisection, that brings each series' roughness up to target."""
        lo, hi = np.zeros(len(n)), np.ones(len(n))
        for _ in range(BLEND_STEPS):
            a = (lo + hi) / 2
            below = series_roughness(ev, sid, n, blend(a, x)) < target
            lo, hi = np.where(below, a, lo), np.where(below, hi, a)
        return np.where(target <= series_roughness(ev, sid, n, m_t[sid] + s_t[sid] * x), 0.0, (lo + hi) / 2)

    a = fit_blend(x0)
    # retune: blending back raises the long-gap jumps again, so re-tune the correlations with the weights fixed.
    if retune:
        for _ in range(RHO_PASSES * retune):
            cur, cnt = pair_stats(ev, blend(a, std(recolor(ev, u, rho))))
            tune = (cnt >= MIN_PAIRS) & (ref.pairs >= MIN_PAIRS) & (cur > 0)
            rho = np.clip(np.where(tune, 1 - (1 - rho) * np.clip(ref.sq / np.where(cur > 0, cur, 1), .5, 2), rho), -.9, .999)
        x0 = std(recolor(ev, u, rho))
    return blend(a, x0)


def marginal_fix(lab, y):
    """Replace each lab's generated scores by the exact normal scores of their ranks (order and ties-by-order kept)."""
    out = y.copy()
    for _, ix in by_lab(lab):
        ranks = np.argsort(np.argsort(y[ix], kind="stable"), kind="stable")
        out[ix] = ndtri((ranks + 0.5) / len(ix))
    return out


def load_fit(name, fits):
    p = torch.load(os.path.join(fits, "prep.pt"), weights_only=False)
    codec = Codec(**p["codec"])
    model = MODELS[name](len(codec.itemids), [len(l) for l in codec.cov_levels]).to(DEVICE)
    return p, codec, model


def cmd_prep(prepared, fits):
    print("Reading inputs")
    codec, ev = load_real(os.path.join(prepared, "events.csv"), os.path.join(prepared, "patients.csv"))
    n_pat = len(ev.ptr) - 1
    perm = np.random.default_rng(SPLIT_SEED).permutation(n_pat)
    n_val = max(1, round(0.2 * n_pat))
    os.makedirs(fits, exist_ok=True)
    torch.save({"codec": vars(codec), "events": vars(ev), "val": np.sort(perm[:n_val]), "train": np.sort(perm[n_val:])},
               os.path.join(fits, "prep.pt"))
    print("prep.pt")


def cmd_train(name, fits):
    # Repeatable training: seed before the model is built and use deterministic kernels where torch has them.
    os.environ.setdefault("CUBLAS_WORKSPACE_CONFIG", ":4096:8")
    torch.use_deterministic_algorithms(True, warn_only=True)
    torch.backends.cudnn.benchmark = False
    torch.set_num_threads(4)
    torch.manual_seed(TRAIN_SEED)
    np.random.seed(TRAIN_SEED)
    p, codec, model = load_fit(name, fits)
    ev, out = SimpleNamespace(**p["events"]), os.path.join(fits, name)
    os.makedirs(out, exist_ok=True)
    for stale in ("model.pt", "converged"):
        if os.path.exists(os.path.join(out, stale)):
            os.remove(os.path.join(out, stale))
    print("Training", name, "on", DEVICE)
    tr, va = take(ev, p["train"]), take(ev, p["val"])
    # The network learns only what the fixed effects leave over.
    beta, n_cov = offset_beta(p, codec), [len(l) for l in codec.cov_levels]
    tr.y, va.y = tr.y - offset_of(tr, n_cov, beta), va.y - offset_of(va, n_cov, beta)
    print("fixed-effect offset: yes")
    rows, stopped = fit(model, tr, va)
    torch.save(model.state_dict(), os.path.join(out, "model.pt"))
    with open(os.path.join(out, "train_log.csv"), "w") as fh:
        fh.write("epoch,train_loss,val_loss\n" + "".join(f"{e},{a:.6f},{b:.6f}\n" for e, a, b in rows))
    if stopped:
        open(os.path.join(out, "converged"), "w").close()
    print("model.pt")
    print("train_log.csv")
    print("early stopping reached:", "yes" if stopped else "no")


def cmd_sample(name, fits, stage1_dir, out_csv):
    import pandas as pd
    if not os.environ.get("SEED", "").lstrip("-").isdigit():
        raise ValueError("SEED is required")
    seed = int(os.environ["SEED"])
    p, codec, model = load_fit(name, fits)
    model.load_state_dict(torch.load(os.path.join(fits, name, "model.pt"), map_location=DEVICE))
    model.eval()
    print("Reading skeleton")
    ev, n_rows = load_skeleton(os.path.join(stage1_dir, "synthetic_labevents.csv"), codec)
    print("Sampling", name, "on", DEVICE)
    y = model.sample(ev, seed)
    y = y + offset_of(ev, [len(l) for l in codec.cov_levels], offset_beta(p, codec))
    tr = take(SimpleNamespace(**p["events"]), p["train"])
    ref = series_summary(tr, tr.y)[1:] + (series_cell(tr),)
    for _ in range(SERIES_FIX):
        y = series_fix(ev, y, ref)
        y = marginal_fix(ev.lab, y)
    print("series fix: yes")
    raw = codec.decode(ev.lab, y)
    raw_tr = codec.decode(tr.lab, tr.y)
    mu, sd = lab_scale(tr.lab, raw_tr, tr.n_labs)
    pref = path_reference(tr, (raw_tr - mu[tr.lab]) / sd[tr.lab])
    z = (raw - mu[ev.lab]) / sd[ev.lab]
    for _ in range(PATH_FIX):
        z = path_fix(ev, z, pref, RETUNE[name])
    raw = codec.snap(ev.lab, mu[ev.lab] + sd[ev.lab] * z, PATH_JITTER, seed)
    print("path fix: yes")
    col = np.full(n_rows, np.nan)
    col[ev.row] = raw
    os.makedirs(os.path.dirname(os.path.abspath(out_csv)), exist_ok=True)
    pd.DataFrame({"valuenum": col}).to_csv(out_csv, index=False, na_rep="NA")
    print(os.path.basename(out_csv))


LEVELS = [["No", "Yes"], ["40-59", "60-74", "75+"], ["F", "M"]]


def toy(rng, n_pat):
    """Toy events for selftest: a shared patient effect, a COPD shift and an AR(1) residual. No real data involved."""
    cov = np.stack([rng.integers(0, 2, n_pat), rng.integers(0, 3, n_pat), rng.integers(0, 2, n_pat)], 1)
    rows = []
    for p in range(n_pat):
        shared = rng.normal()
        for l in range(3):
            n = int(rng.integers(20, 90))
            h = np.r_[0.0, np.cumsum(rng.exponential(12.0, n - 1))]
            level, r = 0.6 * shared + 0.5 * cov[p, 0] + rng.normal(0, 0.5), 0.0
            for j in range(n):
                rho = 0.8 * math.exp(-(h[j] - h[j - 1]) / 24) if j else 0.0
                r = rho * r + math.sqrt(1 - rho ** 2) * rng.normal(0, 0.7)
                rows.append((p, float(h[j]), l, round(10 * math.exp(0.3 * (level + r)), 1)))
    rows.sort()                                      # generation order: patient, hours, lab
    pid, hours, lab, value = (np.array(c) for c in zip(*rows))
    return pid.astype(np.int64), lab.astype(np.int64), hours, value, cov


def selftest():
    """Toy data only, so numbers may be printed. The loader checks need pandas."""
    rng = np.random.default_rng(1)
    pid, lab, hours, value, cov = toy(rng, 60)
    codec = Codec.fit(["51001", "51002", "51003"], LEVELS, [value[lab == l] for l in range(3)], [1, 1, 1])
    y = codec.encode(lab, value)
    assert np.allclose(codec.decode(lab, y), value)
    wild = codec.decode(lab, rng.normal(0, 3, len(lab)).astype(np.float32))
    assert all(codec.grid_v[l][0] <= wild[lab == l].min() and wild[lab == l].max() <= codec.grid_v[l][-1] for l in range(3))
    assert np.allclose(np.sort(marginal_fix(lab, y)[lab == 0]), ndtri((np.arange((lab == 0).sum()) + 0.5) / (lab == 0).sum()))
    print("selftest codec: ok")

    ev = make_events(pid, lab, hours, cov, np.arange(len(pid)), 3, y)
    f = features(ev)
    seen, last = {}, {}
    for i in range(len(pid)):                        # brute-force history
        vals = seen.setdefault((pid[i], lab[i]), [])
        assert f["run_n"][i] == len(vals) and abs(f["run_sum"][i] - sum(vals)) < 1e-3
        assert f["prev_y"][i] == (vals[-1] if vals else 0) and (f["first"][i] == (not vals))
        assert (f["last_lab"][i], f["last_y"][i]) == last.get(pid[i], (3, 0))
        vals.append(float(y[i]))
        last[pid[i]] = (lab[i], y[i])
    groups = window_groups(ev, None)
    b = collate(ev, f, groups[:6])
    for i, grp in enumerate(groups[:6]):           # windows are consecutive events, padded on the right
        assert int(b["mask"][i].sum()) == len(grp) and np.array_equal(b["lab"][i, :len(grp)].numpy(), ev.lab[grp])
    assert any(len(g) < WINDOW for g in groups)
    st = SeriesState(1, 3, "cpu")
    zero = torch.zeros(1, dtype=torch.long)
    for e in range(ev.ptr[0], ev.ptr[1]):
        py, rm, rn = st.read(zero, torch.tensor([lab[e]]))
        assert abs(float(py) - f["prev_y"][e]) < 1e-5 and float(rn) == f["run_n"][e]
        assert abs(float(rm) - f["run_sum"][e] / max(f["run_n"][e], 1)) < 1e-4
        st.write(zero, torch.tensor([lab[e]]), torch.tensor([float(y[e])]))
    print("selftest history: ok")
    beta = fit_offset(ev, [2, 3, 2])
    resid = y - offset_of(ev, [2, 3, 2], beta)
    assert (beta[:, 1] > 0.2).all(), beta[:, 1]  # toy COPD shift is positive in every lab
    assert all(abs(resid[lab == l].mean()) < 1e-3 for l in range(3))
    print("selftest offset: ok")
    sid, s_lab, s_n, s_mean, s_sd = series_summary(ev, y)
    s_cell = series_cell(ev)
    assert np.array_equal(s_cell[sid], (cov[:, 0] * 10000 + cov[:, 1] * 100 + cov[:, 2])[pid])
    sub = take(ev, np.array([7, 2]))
    assert np.array_equal(series_cell(sub), np.repeat((cov[:, 0] * 10000 + cov[:, 1] * 100 + cov[:, 2])[[7, 2]], 3))
    cells = np.repeat(np.arange(7), MIN_PATIENTS)
    labs, lengths, spread = np.zeros(len(cells), np.int64), np.full(len(cells), 2), np.ones(len(cells))
    labs[cells == 1], lengths[cells == 5], spread[cells == 3] = 1, 1, 0
    keep = (cells != 2) & (np.arange(len(cells)) != len(cells) - 1)
    ref_spread = np.where(cells[keep] == 4, 0.0, 2.0)
    scaled = cov_scale(cells, labs, lengths, spread, cells[keep], np.zeros(keep.sum(), np.int64),
                       lengths[keep], ref_spread)
    expected = spread.copy()
    expected[cells == 0] = 2
    assert np.array_equal(scaled, expected)
    assert cov_scale(*(np.array([], np.int64),) * 8).size == 0
    truth = (s_lab, s_n, s_mean, s_sd, s_cell)
    bad = 0.5 * s_mean[sid] + 2.0 * (y - s_mean[sid])  # monotone distortion of every series' level and spread
    fixed = series_fix(ev, bad, truth)
    G = len(LENGTH_EDGES) + 1
    key = s_lab * G + np.searchsorted(LENGTH_EDGES, s_n, side="right")
    full = np.isin(key, [k for k, ix in index_groups(key).items() if len(ix) >= MIN_PATIENTS])
    assert np.isfinite(fixed).all() and full.any()
    _, _, _, fixed_mean, fixed_sd = series_summary(ev, fixed)
    target_sd = cov_scale(s_cell, s_lab, s_n, cell_map(s_lab, s_n, series_summary(ev, bad)[-1],
                          s_lab, s_n, s_sd, multi=True), s_cell, s_lab, s_n, s_sd)
    assert np.allclose(fixed_mean[full], s_mean[full], atol=1e-4)
    assert np.allclose(fixed_sd, target_sd, atol=1e-4)
    print("selftest series fix: ok")
    pref = path_reference(ev, y)
    rough = y + np.random.default_rng(2).normal(0, 0.5, len(y))  # own rng: later toy data stay as before
    fixed = path_fix(ev, rough, pref)
    assert np.isfinite(fixed).all()
    sq_r, cnt_r = pair_stats(ev, rough)
    sq_f, cnt_f = pair_stats(ev, fixed)
    tuned = (cnt_f >= MIN_PAIRS) & (pref.pairs >= MIN_PAIRS) & (pref.sq > 0)
    assert tuned.any()
    err_r, err_f = np.abs(np.log(sq_r[tuned] / pref.sq[tuned])).mean(), np.abs(np.log(sq_f[tuned] / pref.sq[tuned])).mean()
    assert err_f < err_r / 2, (err_r, err_f)
    f_sid, f_lab, f_n, f_mean, f_sd = series_summary(ev, fixed)
    target_sd = cov_scale(s_cell, s_lab, s_n, cell_map(s_lab, s_n, series_summary(ev, rough)[-1],
                          s_lab, s_n, s_sd, multi=True), s_cell, s_lab, s_n, s_sd)
    assert np.allclose(f_sd, target_sd, atol=1e-4)
    for k, ix in index_groups(key).items():
        if len(ix) >= MIN_PATIENTS:
            assert np.allclose(np.sort(f_mean[ix]), np.sort(s_mean[ix]), atol=1e-4)
    assert np.array_equal(codec.snap(lab, value), value)
    big = codec.snap(lab, value + 1e3)
    assert all(big[lab == l].max() <= codec.grid_v[l][-1] for l in range(3))
    jit = codec.snap(lab, value, 0.5, 1)
    assert not np.array_equal(jit, value) and np.array_equal(jit, np.round(jit, 1))
    assert all(codec.grid_v[l][0] <= jit[lab == l].min() and jit[lab == l].max() <= codec.grid_v[l][-1] for l in range(3))
    print("selftest path fix: ok")

    tr, va = take(ev, np.arange(48)), take(ev, np.arange(48, 60))
    ftr = features(tr)
    spid, slab, shours, _, scov = toy(rng, 20)
    sk = make_events(spid, slab, shours, scov, np.arange(len(spid)), 3)
    for name, cls in MODELS.items():
        torch.manual_seed(0)
        model = cls(3, [2, 3, 2]).to(DEVICE)

        def fixed_loss():
            model.eval()
            torch.manual_seed(0)
            with torch.no_grad():
                return epoch_loss(model, tr, ftr, None, 1)

        before = fixed_loss()
        fit(model, tr, va, max_epochs=8, patience=99, warmup=1, steps=1, log=lambda s: None)
        after = fixed_loss()
        assert after < before, (name, before, after)
        model.eval()
        s1, s2, s3 = model.sample(sk, 1), model.sample(sk, 1), model.sample(sk, 2)
        assert s1.shape == (len(sk.lab),) and np.isfinite(s1).all() and np.abs(s1).max() <= Y_CLIP
        assert not np.array_equal(s1, s3) and (DEVICE != "cpu" or np.array_equal(s1, s2))
        raw = codec.decode(sk.lab, s1)
        assert all(codec.grid_v[l][0] <= raw[sk.lab == l].min() and raw[sk.lab == l].max() <= codec.grid_v[l][-1] for l in range(3))
        print(f"selftest {name}: ok (loss {before:.3f} -> {after:.3f})")

    selftest_loaders()


def selftest_loaders():
    try:
        import pandas as pd
    except ImportError:
        print("selftest loaders: skipped (pandas missing)")
        return
    import io
    rng = np.random.default_rng(2)
    pid, lab, hours, value, cov = toy(rng, 30)
    ids = [f"P{p:03d}" for p in range(30)]
    t0 = pd.Timestamp("2150-01-01", tz="UTC")
    stamp = [(t0 + pd.Timedelta(seconds=round(float(h) * 3600))).strftime("%Y-%m-%d %H:%M:%S") for h in hours]
    events = pd.DataFrame({"patient_id": [ids[p] for p in pid], "event_id": [f"L{i:07d}" for i in range(len(pid))],
                           "itemid": [str(51001 + l) for l in lab], "charttime": stamp, "valuenum": [repr(float(v)) for v in value],
                           "flag": "x"})
    extra = pd.DataFrame({"patient_id": [ids[0], ids[0], ids[1], ids[2], ids[2], ids[3], ids[3]],
                          "event_id": [f"X{i}" for i in range(7)],
                          "itemid": [events["itemid"][0], "51001", "51001", "59999", "59999", "59999", "59999"],
                          "charttime": [stamp[0], stamp[0], "", stamp[0], stamp[1], stamp[0], stamp[1]],
                          "valuenum": [events["valuenum"][0], "NA", "5.0", "1.0", "2.0", "1.5", "2.5"], "flag": "x"})
    patients = pd.DataFrame({"patient_id": ids, "copd": np.where(cov[:, 0] == 1, "Yes", "No"),
                             "age_band": [LEVELS[1][a] for a in cov[:, 1]], "gender": [LEVELS[2][a] for a in cov[:, 2]],
                             "n_labs": 1})
    codec2, ev2 = load_real(io.StringIO(pd.concat([events, extra]).to_csv(index=False)), io.StringIO(patients.to_csv(index=False)))
    # the exact duplicate, the NA value, the blank time and the 2-patient lab must all be dropped
    assert codec2.itemids == ["51001", "51002", "51003"] and len(ev2.lab) == len(pid) and len(ev2.ptr) == 31
    assert (ev2.gap >= 0).all() and (ev2.hours[ev2.prev < 0] == 0).all() and codec2.decimals == [1, 1, 1]
    assert np.allclose(np.sort(codec2.decode(ev2.lab, ev2.y)), np.sort(value))
    spid, slab, shours, svalue, scov = toy(rng, 10)
    sk_df = pd.DataFrame({"synthetic_patient_id": [f"S_{p + 1:06d}" for p in spid], "synthetic_lab_index": 0,
                          "itemid": [str(51001 + l) for l in slab], "valuenum": svalue, "hours_since_series_start": shours,
                          "copd": np.where(scov[spid, 0] == 1, "1", "0"), "age_band": [LEVELS[1][a] for a in scov[spid, 1]],
                          "gender": [LEVELS[2][a] for a in scov[spid, 2]], "category": "c"})
    sk_df["synthetic_lab_index"] = sk_df.groupby("synthetic_patient_id").cumcount() + 1
    sk_df.loc[5, "hours_since_series_start"] = np.nan          # fallback row: keep stage 1's value
    sk_df.loc[9, "itemid"] = "59999"                           # lab the codec does not know
    sk_df.loc[12, "valuenum"] = np.nan                         # non-numeric row
    sk2, n_rows = load_skeleton(io.StringIO(sk_df.to_csv(index=False)), codec2)
    assert n_rows == len(sk_df) and sorted(set(range(n_rows)) - set(sk2.row.tolist())) == [5, 9, 12]
    assert (sk2.cov[:, 0] == scov[:, 0]).all() and (np.diff(sk2.ptr) > 0).all()
    print("selftest loaders: ok")


def main(argv):
    cmd = argv[0] if argv else ""
    if cmd == "prep" and len(argv) == 3:
        cmd_prep(*argv[1:])
    elif cmd == "train" and len(argv) == 3 and argv[1] in MODELS:
        cmd_train(argv[1], argv[2])
    elif cmd == "sample" and len(argv) == 5 and argv[1] in MODELS:
        cmd_sample(*argv[1:])
    else:
        raise ValueError("usage: prep <prepared_dir> <fits> | train <tf|vae> <fits> | "
                         "sample <tf|vae> <fits> <stage1_dir> <values.csv> | selftest")


if __name__ == "__main__":
    sys.stdout.reconfigure(line_buffering=True)  # epoch lines reach the log as they happen
    command = sys.argv[1] if len(sys.argv) > 1 else ""
    if command == "selftest":
        selftest()
        sys.exit(0)
    try:
        if DEVICE.startswith("cuda"):
            torch.cuda.set_per_process_memory_fraction(0.2)  # GB10 shares memory with the host: an OOM would not fail fast
        main(sys.argv[1:])
        print(f"stage2 {command} complete: yes")
    except Exception:
        # Tracebacks can quote data values: keep them in a file, never on the console.
        with open(os.environ.get("STAGE2_ERROR_LOG", "stage2_error.log"), "w") as fh:
            traceback.print_exc(file=fh)
        print(f"stage2 {command} complete: no")
        sys.exit(1)
