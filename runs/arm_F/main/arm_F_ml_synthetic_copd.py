#!/usr/bin/env python3
# ARM F ("Arm ML"): learned lab values on Arm E's synthetic patients and lab schedule.
# Usage (console prints stages, files, yes/no and whole-dataset loss per epoch only):
#   python arm_F_ml_synthetic_copd.py prep   <03_internal_analytic_dataset.csv> <02_patient_summary_baseline.csv> <FITS_DIR>
#   python arm_F_ml_synthetic_copd.py train  <vae|tf|diff> <FITS_DIR>
#   python arm_F_ml_synthetic_copd.py sample <vae|tf|diff> <FITS_DIR> <synthetic_E_labevents.csv> <values.csv>
#   python arm_F_ml_synthetic_copd.py selftest
# Real rows are cleaned like Arm E: finite value and time, exact duplicates dropped, labs seen in >= MIN_PATIENTS patients.
# Time is hours since each (patient, lab) series start, as in Arm E and the utility harness: there is no shared clock.
# Values are modelled as per-lab normal scores; decoding keeps each value inside its lab's observed range and precision.
#   vae:  patient latent -> one latent per (patient, lab) series -> level, slope and scale; continuous-time AR(1) residual.
#   tf:   causal transformer over the patient's events; each value is one of 64 quantile bins.
#   diff: v-prediction diffusion over 128-event windows, conditioned on each series' earlier values and window neighbours.
# sample writes one valuenum per skeleton row (NA = keep Arm E's value); arm_F_finish.R splices it into the lab file.
# Before decoding, series and marginals are calibrated, SERIES_FIX times (default 1; 0 = series step off):
#   series_fix maps each (patient, lab) series' mean and SD onto the training patients' distributions within the same lab
#   and series-length group, so per-series level and volatility match the real data; the model keeps the ordering.
#   marginal_fix (MARGINAL_FIX=0 turns it off) re-ranks each lab's scores onto exact normal scores, so every lab's
#   synthetic marginal matches the real one; sequential samplers otherwise drift in mean.
# After decoding, path_fix (PATH_FIX passes, default 1; 0 = off) calibrates each series on the raw scale: level and SD are
#   quantile-mapped per lab and length group, a gap-binned AR(1) recolouring matches real squared jumps, and each series'
#   roughness is mapped. Values get PATH_JITTER reporting steps of noise, then are rounded to the lab's grid.
# Env: SEED, MIN_PATIENTS, MAX_EPOCHS, PATIENCE, SERIES_FIX, MARGINAL_FIX, PATH_FIX, PATH_JITTER, ARMF_DEVICE, ARMF_ERROR_LOG.

import math
import os
import sys
import traceback
from types import SimpleNamespace

import numpy as np
import torch
import torch.nn.functional as F
from torch import nn

SEED = int(os.environ.get("SEED", "20260507"))
MIN_PATIENTS = int(os.environ.get("MIN_PATIENTS", "11"))
MAX_EPOCHS = int(os.environ.get("MAX_EPOCHS", "300"))
PATIENCE = int(os.environ.get("PATIENCE", "15"))
MARGINAL_FIX = int(os.environ.get("MARGINAL_FIX", "1"))
SERIES_FIX = int(os.environ.get("SERIES_FIX", "1"))
LENGTH_EDGES = (2, 4, 10, 30)  # series-length groups 1, 2-3, 4-9, 10-29, 30+
PATH_FIX = int(os.environ.get("PATH_FIX", "1"))
PATH_JITTER = float(os.environ.get("PATH_JITTER", "0.5"))
PATH_RETUNE = int(os.environ.get("PATH_RETUNE", "0"))  # re-tune gap correlations after the roughness blend (0 = off)
GAP_EDGES = (1, 6, 24, 72, 336)  # hours: the utility harness's ACF gap bins [0,1) [1,6) [6,24) [24,72) [72,336) [336,inf)
MIN_PAIRS = 50                   # pairs a (lab, gap bin) needs on both sides before its correlation is tuned
RHO_PASSES = 10
BLEND_STEPS = 8
DEVICE = os.environ.get("ARMF_DEVICE") or ("cuda" if torch.cuda.is_available() else "cpu")
COVS = ("copd_public", "age_group_k5", "gender_public")
SPLIT_SEED = 20260507  # the train/validation patient split never depends on SEED
WINDOW = 128           # events per training window (tf, diff) and per diffusion sampling window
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
    # Same rule as Arm E's reporting_decimals(): first k in 0..4 at which every value is a whole number.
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
    nxt = np.full(n, -1, np.int64)                  # next event of the same series, -1 for the last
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


def collate(ev, f, groups, hist):
    """Pad event-index groups to [B, E] CPU tensors. hist adds each series' state before the group's first event."""
    B, E = len(groups), max(len(g) for g in groups)
    idx = np.zeros((B, E), np.int64)
    mask = np.zeros((B, E), bool)
    for i, g in enumerate(groups):
        idx[i, :len(g)] = g
        mask[i, :len(g)] = True
    b = {k: v[idx] for k, v in f.items()}
    b["run_mean"] = b.pop("run_sum") / np.maximum(b["run_n"], 1)
    if hist:
        y, s, h = f["y"], idx[:, :1], ev.prev[idx]
        while (h >= s).any():                       # step back along the series until before the window
            h = np.where(h >= s, ev.prev[np.maximum(h, 0)], h)
        has, h = h >= 0, np.maximum(h, 0)
        b["hist_has"] = has
        b["hist_prev"] = np.where(has, y[h], 0)
        b["hist_n"] = np.where(has, f["run_n"][h] + 1, 0)
        b["hist_mean"] = np.where(has, (f["run_sum"][h] + y[h]) / (f["run_n"][h] + 1), 0)
        end = s + mask.sum(1, keepdims=True)        # the series' neighbours inside the window, as window positions
        b["win_prev"] = np.where(ev.prev[idx] >= s, ev.prev[idx] - s, -1)
        b["win_next"] = np.where((ev.nxt[idx] >= 0) & (ev.nxt[idx] < end), ev.nxt[idx] - s, -1)
    b["mask"] = mask
    ints = ("lab", "last_lab", "win_prev", "win_next")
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


def window_batches(ev, f, rng, hist, size=64):
    groups = window_groups(ev, rng)
    if rng is not None:
        groups = [groups[i] for i in rng.permutation(len(groups))]
    for i in range(0, len(groups), size):
        yield collate(ev, f, groups[i:i + size], hist)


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
        b = collate(ev, f, groups, False)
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
        return window_batches(ev, f, rng, hist=False)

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


class Diff(nn.Module):
    """Diffusion (v-prediction) over one window of a patient's events. Conditioning: each series' values before the
    window, and the noisy values of its neighbouring events inside the window."""
    T, STEPS, CHUNK = 100, 20, 2048
    ETA = float(os.environ.get("ARMF_DIFF_ETA", "0"))  # 0 = DDIM, 1 = ancestral; both failed the untuned fake gate

    def __init__(self, n_labs, n_cov, D=128, layers=3, dropout=0.1):
        super().__init__()
        D = self.D = int(D)
        self.emb = Embed(n_labs, n_cov, D)
        self.num = nn.Linear(13, D)
        self.step = nn.Sequential(nn.Linear(D, D), nn.SiLU(), nn.Linear(D, D))
        layer = nn.TransformerEncoderLayer(D, 4, 2 * D, dropout=float(dropout), batch_first=True, norm_first=True)
        self.net = nn.TransformerEncoder(layer, int(layers), enable_nested_tensor=False)
        self.head = nn.Linear(D, 1)
        t = torch.linspace(0, 1, self.T + 1, dtype=torch.float64)
        f = torch.cos((t + 0.008) / 1.008 * math.pi / 2) ** 2          # cosine noise schedule
        self.register_buffer("abar", torch.cumprod(1 - (1 - f[1:] / f[:-1]).clamp(max=0.999), 0).float())

    def v(self, yt, t, c, lab, hours, gap, first, hist_prev, hist_mean, hist_n, hist_has, win_prev, win_next, mask):
        """Predicted v = sqrt(abar) * noise - sqrt(1 - abar) * y0 for every event. t: long [B] diffusion step."""
        near = [torch.where(p >= 0, yt.gather(1, p.clamp(min=0)), torch.zeros_like(yt)) for p in (win_prev, win_next)]
        num = torch.stack([yt, near[0], (win_prev >= 0).float(), near[1], (win_next >= 0).float(), torch.log1p(hours),
                           torch.log1p(gap), first.float(), hist_prev, hist_mean, torch.log1p(hist_n), hist_has.float(),
                           self.abar[t].sqrt()[:, None].expand_as(yt)], -1)
        freq = torch.exp(-math.log(10000.0) * torch.arange(self.D // 2, device=yt.device) / (self.D // 2))
        te = torch.cat([torch.sin(t[:, None] * freq), torch.cos(t[:, None] * freq)], -1)
        x = self.emb.lab(lab) + self.num(num) + (c + self.step(te))[:, None]
        return self.head(self.net(x, src_key_padding_mask=~mask)).squeeze(-1)

    def batches(self, ev, f, rng):
        return window_batches(ev, f, rng, hist=True)

    def loss(self, b, epoch):
        y = b["y"]
        t = torch.randint(0, self.T, (y.shape[0],), device=y.device)
        ab, noise = self.abar[t][:, None], torch.randn_like(y)
        v = self.v(ab.sqrt() * y + (1 - ab).sqrt() * noise, t, self.emb.covs(b["cov"]), b["lab"], b["hours"], b["gap"],
                   b["first"], b["hist_prev"], b["hist_mean"], b["hist_n"], b["hist_has"], b["win_prev"], b["win_next"], b["mask"])
        return ((v - (ab.sqrt() * noise - (1 - ab).sqrt() * y)) ** 2)[b["mask"]].mean()

    @torch.no_grad()
    def sample(self, ev, seed):
        dev = self.abar.device
        g = torch.Generator(dev).manual_seed(seed)
        t, lens = tensors(ev, dev), np.diff(ev.ptr)
        prev, nxt = torch.as_tensor(ev.prev, device=dev), torch.as_tensor(ev.nxt, device=dev)
        order = np.argsort(-lens, kind="stable")
        out = torch.zeros(len(ev.lab), device=dev)
        steps = torch.linspace(self.T - 1, 0, self.STEPS).round().long().tolist()
        offs = torch.arange(WINDOW, device=dev)
        for c0 in range(0, len(order), self.CHUNK):
            pats = order[c0:c0 + self.CHUNK]
            ln, nb = lens[pats], len(pats)
            start, lnt = torch.as_tensor(ev.ptr[pats], device=dev), torch.as_tensor(ln, device=dev)
            c = self.emb.covs(t.cov[torch.as_tensor(pats, device=dev)])
            st, ar = SeriesState(nb, ev.n_labs, dev), torch.arange(nb, device=dev)
            for w in range(0, int(ln[0]), WINDOW):
                act = int(np.searchsorted(-ln, -w, side="left"))  # patients with more than w events
                mask = (w + offs)[None] < lnt[:act, None]
                e0 = start[:act, None] + w                        # first event of each patient's window
                e = torch.where(mask, e0 + offs[None], e0)
                lab = t.lab[e]
                hp, hm, hn = st.read(ar[:act, None].expand(-1, WINDOW), lab)  # series state before this window
                wp = torch.where(prev[e] >= e0, prev[e] - e0, -1)
                wn = torch.where((nxt[e] >= 0) & (nxt[e] < e0 + mask.sum(1, keepdim=True)), nxt[e] - e0, -1)
                cond = (c[:act], lab, t.hours[e], t.gap[e], t.first[e], hp, hm, hn, hn > 0, wp, wn, mask)
                y = torch.randn(act, WINDOW, generator=g, device=dev)
                for i, s in enumerate(steps):                                # strided DDIM
                    ab = self.abar[s]
                    ab_next = self.abar[steps[i + 1]] if i + 1 < len(steps) else torch.ones((), device=dev)
                    v = self.v(y, torch.full((act,), s, device=dev), *cond)
                    y0 = (ab.sqrt() * y - (1 - ab).sqrt() * v).clamp(-Y_CLIP, Y_CLIP)
                    en = (y - ab.sqrt() * y0) / (1 - ab).sqrt()
                    sigma = self.ETA * ((1 - ab_next) / (1 - ab) * (1 - ab / ab_next)).sqrt()
                    y = ab_next.sqrt() * y0 + (1 - ab_next - sigma ** 2).clamp(min=0).sqrt() * en \
                        + sigma * torch.randn(y.shape, generator=g, device=dev)
                for j in range(WINDOW):                                      # one event per patient per write
                    mj = mask[:, j]
                    st.write(ar[:act][mj], lab[:, j][mj], y[:, j][mj])
                out[e[mask]] = y[mask]
        return out.clamp(-Y_CLIP, Y_CLIP).cpu().numpy()


MODELS = {"vae": VAE, "tf": TF, "diff": Diff}


def model_class(name):
    """'vae', or 'vae0', 'vae1'...: a digit suffix names a separate fit (its own fits/<name>/) of the same model."""
    return MODELS.get(name.rstrip("0123456789"))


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
        torch.manual_seed(SEED * 1000 + epoch)
        train = epoch_loss(model, tr, ftr, np.random.default_rng(SEED + epoch), epoch, opt, steps)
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
    """copd_public through arm_C_shared.R's yes_no(); the other covariates through clean_chr()."""
    out = []
    for v in COVS:
        s = df[v].astype(object)
        low = s.astype(str).str.strip().str.lower()
        s = s.where(~(s.isna() | low.isin(["", "na", "nan", "null"])), "Unknown").astype(str)
        if v == "copd_public":
            s = s.str.lower().map(lambda x: "Yes" if x in ("yes", "y", "1", "true", "t")
                                  else "No" if x in ("no", "n", "0", "false", "f") else "Unknown")
        out.append(s)
    return out


def load_real(events_csv, patients_csv):
    """Arm E's cleaning (arm_E_hybrid_synthetic_copd.R main(): pt, num_ev, ded_ev, items$eligible)."""
    import pandas as pd
    pt = read_csv(patients_csv, ["public_patient_id", *COVS]).drop_duplicates("public_patient_id")
    for v, col in zip(COVS, clean_covs(pt)):
        pt[v] = col
    ev = read_csv(events_csv, ["public_patient_id", "labevent_id", "itemid", "charttime_parsed", "valuenum"])
    ev = ev[ev["public_patient_id"].isin(pt["public_patient_id"])].copy()
    ev["value"] = pd.to_numeric(ev["valuenum"], errors="coerce")
    when = pd.to_datetime(ev["charttime_parsed"], utc=True, errors="coerce")
    ev["t"] = (when - pd.Timestamp(0, tz="UTC")).dt.total_seconds() / 3600
    num = ev[np.isfinite(ev["value"]) & np.isfinite(ev["t"])]
    stats = num.groupby("itemid").agg(n_patients=("public_patient_id", "nunique"), sd=("value", "std"))
    itemids = sorted(stats.index[(stats["n_patients"] >= MIN_PATIENTS) & np.isfinite(stats["sd"]) & (stats["sd"] > 0)])
    if not itemids:
        raise ValueError("No numeric labs")
    by_item = num.groupby("itemid")["value"]
    decimals = [reporting_decimals(by_item.get_group(i).to_numpy()) for i in itemids]
    ded = num.drop_duplicates(["public_patient_id", "itemid", "charttime_parsed", "value"])
    ded = ded[ded["itemid"].isin(itemids)].sort_values(["public_patient_id", "itemid", "t", "labevent_id"], kind="stable")
    ded["hours"] = ded["t"] - ded.groupby(["public_patient_id", "itemid"])["t"].transform("min")
    ded = ded.sort_values(["public_patient_id", "hours", "itemid"], kind="stable")  # generation order, as Arm E writes it
    lab = pd.Categorical(ded["itemid"], categories=itemids).codes.astype(np.int64)
    pids, pid = np.unique(ded["public_patient_id"].to_numpy(), return_inverse=True)
    value = ded["value"].to_numpy()
    cov_levels = [sorted(pt[v].unique()) for v in COVS]
    ptc = pt.set_index("public_patient_id").loc[pids]
    cov = np.stack([pd.Categorical(ptc[v], categories=l).codes for v, l in zip(COVS, cov_levels)], 1).astype(np.int64)
    codec = Codec.fit(itemids, cov_levels, [value[lab == l] for l in range(len(itemids))], decimals)
    return codec, make_events(pid, lab, ded["hours"].to_numpy(), cov, np.arange(len(pid)), len(itemids), codec.encode(lab, value))


def load_skeleton(path, codec):
    """Modelled rows of an Arm E lab file: a lab the codec knows, a finite Arm E value and a finite series time."""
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
    return np.hstack([np.ones((len(pid), 1)), *dummies, yrs, dummies[0] * yrs])  # COVS[0] is copd_public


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


def series_fix(ev, y, ref):
    """Within each lab and series-length group, map series means and SDs onto the training patients' distributions.
    ref = (lab, length, mean, SD) per real training series. The model keeps the ordering and each series' shape."""
    sid, lab, n, mean, sd = series_summary(ev, y)
    r_lab, r_n, r_mean, r_sd = ref
    new_mean = cell_map(lab, n, mean, r_lab, r_n, r_mean)
    target = cell_map(lab, n, sd, r_lab, r_n, r_sd, multi=True)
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
                           within=within)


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


def path_fix(ev, z, ref):
    """Map series level and SD onto ref, recolour to match ref's squared jumps per gap bin, then blend each series back
    towards its own path until its roughness matches ref's within the lab and length group."""
    sid, lab, n, mean, sd = series_summary(ev, z)
    m_t = cell_map(lab, n, mean, ref.lab, ref.n, ref.mean)
    s_t = cell_map(lab, n, sd, ref.lab, ref.n, ref.sd, multi=True)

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
    # PATH_RETUNE: blending back raises the long-gap jumps again, so re-tune the correlations with the weights fixed.
    if PATH_RETUNE:
        for _ in range(RHO_PASSES * PATH_RETUNE):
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


def load_hparams(name, fits):
    """Tuned hyperparameters chosen by `pick`, or {} for the defaults."""
    import json
    path = os.path.join(fits, name, "hparams.json")
    if not os.path.exists(path):
        return {}
    with open(path) as fh:
        return json.load(fh)


def load_fit(name, fits):
    p = torch.load(os.path.join(fits, "prep.pt"), weights_only=False)
    codec = Codec(**p["codec"])
    hp = load_hparams(name, fits)
    kw = {k: v for k, v in hp.items() if k not in ("lr", "weight_decay", "offset")}  # unknown keys fail in the constructor
    model = model_class(name)(len(codec.itemids), [len(l) for l in codec.cov_levels], **kw).to(DEVICE)
    return p, codec, model, hp


def cmd_prep(events_csv, patients_csv, fits):
    print("Reading inputs")
    codec, ev = load_real(events_csv, patients_csv)
    n_pat = len(ev.ptr) - 1
    perm = np.random.default_rng(SPLIT_SEED).permutation(n_pat)
    n_val = max(1, round(0.2 * n_pat))
    os.makedirs(fits, exist_ok=True)
    torch.save({"codec": vars(codec), "events": vars(ev), "val": np.sort(perm[:n_val]), "train": np.sort(perm[n_val:])},
               os.path.join(fits, "prep.pt"))
    print("prep.pt")


def cmd_train(name, fits):
    p, codec, model, hp = load_fit(name, fits)
    ev, out = SimpleNamespace(**p["events"]), os.path.join(fits, name)
    os.makedirs(out, exist_ok=True)
    for stale in ("model.pt", "converged"):
        if os.path.exists(os.path.join(out, stale)):
            os.remove(os.path.join(out, stale))
    print("Training", name, "on", DEVICE, "with", "tuned" if set(hp) - {"offset"} else "default", "hyperparameters")
    tr, va = take(ev, p["train"]), take(ev, p["val"])
    if hp.get("offset"):                        # the network learns only what the fixed effects leave over
        beta, n_cov = offset_beta(p, codec), [len(l) for l in codec.cov_levels]
        tr.y, va.y = tr.y - offset_of(tr, n_cov, beta), va.y - offset_of(va, n_cov, beta)
        print("fixed-effect offset: yes")
    rows, stopped = fit(model, tr, va,
                        lr=hp.get("lr", 1e-3), weight_decay=hp.get("weight_decay", 1e-2))
    torch.save(model.state_dict(), os.path.join(out, "model.pt"))
    with open(os.path.join(out, "train_log.csv"), "w") as fh:
        fh.write("epoch,train_loss,val_loss\n" + "".join(f"{e},{a:.6f},{b:.6f}\n" for e, a, b in rows))
    if stopped:
        open(os.path.join(out, "converged"), "w").close()
    print("model.pt")
    print("train_log.csv")
    print("early stopping reached:", "yes" if stopped else "no")


def cmd_sample(name, fits, skeleton_csv, out_csv):
    import pandas as pd
    p, codec, model, hp = load_fit(name, fits)
    model.load_state_dict(torch.load(os.path.join(fits, name, "model.pt"), map_location=DEVICE))
    model.eval()
    print("Reading skeleton")
    ev, n_rows = load_skeleton(skeleton_csv, codec)
    print("Sampling", name, "on", DEVICE)
    y = model.sample(ev, SEED)
    if hp.get("offset"):
        y = y + offset_of(ev, [len(l) for l in codec.cov_levels], offset_beta(p, codec))
    ref = None
    tr = take(SimpleNamespace(**p["events"]), p["train"]) if SERIES_FIX or PATH_FIX else None
    if SERIES_FIX:
        ref = series_summary(tr, tr.y)[1:]
    for _ in range(max(SERIES_FIX, 1)):
        if SERIES_FIX:
            y = series_fix(ev, y, ref)
        if MARGINAL_FIX:
            y = marginal_fix(ev.lab, y)
    print("series fix:", "yes" if SERIES_FIX else "no")
    raw = codec.decode(ev.lab, y)
    if PATH_FIX:
        raw_tr = codec.decode(tr.lab, tr.y)
        mu, sd = lab_scale(tr.lab, raw_tr, tr.n_labs)
        pref = path_reference(tr, (raw_tr - mu[tr.lab]) / sd[tr.lab])
        z = (raw - mu[ev.lab]) / sd[ev.lab]
        for _ in range(PATH_FIX):
            z = path_fix(ev, z, pref)
        raw = codec.snap(ev.lab, mu[ev.lab] + sd[ev.lab] * z, PATH_JITTER, SEED)
    print("path fix:", "yes" if PATH_FIX else "no")
    col = np.full(n_rows, np.nan)
    col[ev.row] = raw
    os.makedirs(os.path.dirname(os.path.abspath(out_csv)), exist_ok=True)
    pd.DataFrame({"valuenum": col}).to_csv(out_csv, index=False, na_rep="NA")
    print(os.path.basename(out_csv))


# Capacity-capped search spaces: no config exceeds roughly 4x the default's parameters.
# Sampling-only knobs (tf CTX, diff STEPS and ETA) do not change the loss, so they are not tuned.
SPACES = {
    "vae": {"Z": [8, 16, 32], "D": [16, 32, 64], "H": [64, 128, 256], "WARM": [10, 20, 40]},
    "tf": {"D": [64, 96, 128], "layers": [1, 2, 3], "K": [32, 64, 128], "dropout": [0.0, 0.1, 0.2]},
    "diff": {"D": [96, 128, 192], "layers": [2, 3, 4], "dropout": [0.0, 0.1, 0.2]},
}


def cmd_tune(name, fits, n_trials, conc):
    """Ray Tune: Optuna TPE search + ASHA, minimising the best whole-dataset validation loss."""
    os.environ["RAY_USAGE_STATS_ENABLED"] = "0"  # no telemetry off the box
    import json
    import ray
    from ray import tune
    from ray.tune.schedulers import ASHAScheduler
    from ray.tune.search import ConcurrencyLimiter
    from ray.tune.search.optuna import OptunaSearch
    n_trials, conc = int(n_trials), int(conc)
    prep = os.path.abspath(os.path.join(fits, "prep.pt"))
    out = os.path.abspath(os.path.join(fits, name))
    os.makedirs(out, exist_ok=True)
    gpu = DEVICE.startswith("cuda")
    space = {k: tune.choice(v) for k, v in SPACES[name.rstrip("0123456789")].items()}
    space.update(lr=tune.loguniform(3e-4, 3e-3), weight_decay=tune.loguniform(1e-4, 1e-1))

    def trial(config):
        torch.set_num_threads(2)
        if gpu:
            torch.cuda.set_per_process_memory_fraction(0.08)  # 4 trials stay inside the container's 48 GiB
        p = torch.load(prep, weights_only=False)
        ev, codec = SimpleNamespace(**p["events"]), p["codec"]
        hp = dict(config)
        lr, wd = hp.pop("lr"), hp.pop("weight_decay")
        torch.manual_seed(SEED)
        model = model_class(name)(len(codec["itemids"]), [len(l) for l in codec["cov_levels"]], **hp).to(DEVICE)
        fit(model, take(ev, p["train"]), take(ev, p["val"]), log=lambda s: None, lr=lr, weight_decay=wd,
            report=lambda epoch, val, best: tune.report({"best_val": best if math.isfinite(best) else val}))

    print("Tuning", name, "with", n_trials, "trials,", conc, "at a time")
    ray.init(include_dashboard=False, log_to_driver=False, configure_logging=False,
             num_cpus=2 * conc, num_gpus=1 if gpu else 0)
    try:
        tuner = tune.Tuner(
            tune.with_resources(trial, {"cpu": 2, "gpu": 1 / conc if gpu else 0}),
            param_space=space,
            tune_config=tune.TuneConfig(
                metric="best_val", mode="min", num_samples=n_trials,
                search_alg=ConcurrencyLimiter(OptunaSearch(seed=SEED), max_concurrent=conc),
                # the VAE's validation loss is not comparable until its warm-up (at most 40 epochs) is over
                scheduler=ASHAScheduler(max_t=MAX_EPOCHS, grace_period=45 if name == "vae" else 10, reduction_factor=3)),
            run_config=tune.RunConfig(storage_path=out, name="tune_ray", verbose=0))
        df = tuner.fit().get_dataframe()
    finally:
        ray.shutdown()
    cfg = [c for c in df.columns if c.startswith("config/")]
    df = df[np.isfinite(df["best_val"].astype(float))].sort_values("best_val", kind="stable")
    if not len(df):
        raise RuntimeError("no successful trials")
    tab = df[["best_val", "training_iteration"] + cfg].rename(
        columns={"training_iteration": "epochs", **{c: c[len("config/"):] for c in cfg}})
    tab.insert(0, "rank", range(1, len(tab) + 1))
    tab.to_csv(os.path.join(out, "tune_trials.csv"), index=False)
    keys = [c[len("config/"):] for c in cfg]
    ranked = [{k: (v.item() if hasattr(v, "item") else v) for k, v in row.items()} for row in tab[keys].head(3).to_dict("records")]
    with open(os.path.join(out, "hparams_ranked.json"), "w") as fh:
        json.dump(ranked, fh, indent=1)
    print(f"successful trials: {len(tab)} of {n_trials}")
    print("tune_trials.csv")
    print("hparams_ranked.json")


def cmd_pick(name, fits, rank):
    import json
    with open(os.path.join(fits, name, "hparams_ranked.json")) as fh:
        ranked = json.load(fh)
    k = int(rank)
    if not 1 <= k <= len(ranked):
        raise ValueError("no such rank")
    with open(os.path.join(fits, name, "hparams.json"), "w") as fh:
        json.dump(ranked[k - 1], fh)
    print("hparams.json")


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
    b = collate(ev, f, groups[:6], True)
    for i, grp in enumerate(groups[:6]):
        for j, e in enumerate(grp):
            before = [float(y[k]) for k in range(ev.ptr[pid[e]], grp[0]) if lab[k] == lab[e]]
            assert bool(b["hist_has"][i, j]) == bool(before) and int(b["hist_n"][i, j]) == len(before)
            if before:
                assert abs(float(b["hist_prev"][i, j]) - before[-1]) < 1e-5
                assert abs(float(b["hist_mean"][i, j]) - sum(before) / len(before)) < 1e-4
            inside = [int(k - grp[0]) for k in grp if lab[k] == lab[e]]
            at = inside.index(j)
            assert int(b["win_prev"][i, j]) == (inside[at - 1] if at else -1)
            assert int(b["win_next"][i, j]) == (inside[at + 1] if at + 1 < len(inside) else -1)
    assert any(len(g) < WINDOW for g in groups) and any(bool(b["hist_has"][i].any()) for i in range(6))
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
    truth = (s_lab, s_n, s_mean, s_sd)
    bad = 0.5 * s_mean[sid] + 2.0 * (y - s_mean[sid])  # monotone distortion of every series' level and spread
    fixed = series_fix(ev, bad, truth)
    G = len(LENGTH_EDGES) + 1
    key = s_lab * G + np.searchsorted(LENGTH_EDGES, s_n, side="right")
    full = np.isin(key, [k for k, ix in index_groups(key).items() if len(ix) >= MIN_PATIENTS])
    assert np.isfinite(fixed).all() and full.any()
    assert np.allclose(fixed[full[sid]], y[full[sid]], atol=1e-4)  # ranks are unchanged, so the map restores y exactly
    assert np.allclose(series_fix(ev, y, truth)[full[sid]], y[full[sid]], atol=1e-4)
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
    for k, ix in index_groups(key).items():
        if len(ix) >= MIN_PATIENTS:
            assert np.allclose(np.sort(f_mean[ix]), np.sort(s_mean[ix]), atol=1e-4)
            assert np.allclose(np.sort(f_sd[ix]), np.sort(s_sd[ix]), atol=1e-4)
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
        for pick in (0, -1):                         # smallest and largest config of the tuning space must build and sample
            hp = {k: v[pick] for k, v in SPACES[name].items()}
            torch.manual_seed(0)
            alt = cls(3, [2, 3, 2], **hp).to(DEVICE)
            fit(alt, tr, va, max_epochs=2, patience=99, warmup=1, steps=1, log=lambda s: None, lr=3e-4, weight_decay=1e-4)
            alt.eval()
            assert np.isfinite(alt.sample(sk, 1)).all(), (name, hp)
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
    events = pd.DataFrame({"public_patient_id": [ids[p] for p in pid], "labevent_id": [f"L{i:07d}" for i in range(len(pid))],
                           "itemid": [str(51001 + l) for l in lab], "charttime_parsed": stamp, "valuenum": [repr(float(v)) for v in value],
                           "flag": "x"})
    extra = pd.DataFrame({"public_patient_id": [ids[0], ids[0], ids[1], ids[2], ids[2], ids[3], ids[3]],
                          "labevent_id": [f"X{i}" for i in range(7)],
                          "itemid": [events["itemid"][0], "51001", "51001", "59999", "59999", "59999", "59999"],
                          "charttime_parsed": [stamp[0], stamp[0], "", stamp[0], stamp[1], stamp[0], stamp[1]],
                          "valuenum": [events["valuenum"][0], "NA", "5.0", "1.0", "2.0", "1.5", "2.5"], "flag": "x"})
    patients = pd.DataFrame({"public_patient_id": ids, "copd_public": np.where(cov[:, 0] == 1, "Yes", "No"),
                             "age_group_k5": [LEVELS[1][a] for a in cov[:, 1]], "gender_public": [LEVELS[2][a] for a in cov[:, 2]],
                             "n_labs": 1})
    codec2, ev2 = load_real(io.StringIO(pd.concat([events, extra]).to_csv(index=False)), io.StringIO(patients.to_csv(index=False)))
    # the exact duplicate, the NA value, the blank time and the 2-patient lab must all be dropped
    assert codec2.itemids == ["51001", "51002", "51003"] and len(ev2.lab) == len(pid) and len(ev2.ptr) == 31
    assert (ev2.gap >= 0).all() and (ev2.hours[ev2.prev < 0] == 0).all() and codec2.decimals == [1, 1, 1]
    assert np.allclose(np.sort(codec2.decode(ev2.lab, ev2.y)), np.sort(value))
    spid, slab, shours, svalue, scov = toy(rng, 10)
    sk_df = pd.DataFrame({"synthetic_patient_id": [f"E_{p + 1:06d}" for p in spid], "synthetic_lab_index": 0,
                          "itemid": [str(51001 + l) for l in slab], "valuenum": svalue, "hours_since_series_start": shours,
                          "copd_public": np.where(scov[spid, 0] == 1, "1", "0"), "age_group_k5": [LEVELS[1][a] for a in scov[spid, 1]],
                          "gender_public": [LEVELS[2][a] for a in scov[spid, 2]], "category": "c"})
    sk_df["synthetic_lab_index"] = sk_df.groupby("synthetic_patient_id").cumcount() + 1
    sk_df.loc[5, "hours_since_series_start"] = np.nan          # fallback row: keep Arm E's value
    sk_df.loc[9, "itemid"] = "59999"                           # lab the codec does not know
    sk_df.loc[12, "valuenum"] = np.nan                         # non-numeric row
    sk2, n_rows = load_skeleton(io.StringIO(sk_df.to_csv(index=False)), codec2)
    assert n_rows == len(sk_df) and sorted(set(range(n_rows)) - set(sk2.row.tolist())) == [5, 9, 12]
    assert (sk2.cov[:, 0] == scov[:, 0]).all() and (np.diff(sk2.ptr) > 0).all()
    print("selftest loaders: ok")


def main(argv):
    cmd = argv[0] if argv else ""
    if cmd == "prep" and len(argv) == 4:
        cmd_prep(*argv[1:])
    elif cmd == "train" and len(argv) == 3 and model_class(argv[1]):
        cmd_train(argv[1], argv[2])
    elif cmd == "sample" and len(argv) == 5 and model_class(argv[1]):
        cmd_sample(*argv[1:])
    elif cmd == "tune" and len(argv) == 5 and model_class(argv[1]):
        cmd_tune(*argv[1:])
    elif cmd == "pick" and len(argv) == 4 and model_class(argv[1]):
        cmd_pick(*argv[1:])
    else:
        raise ValueError("usage: prep <03> <02> <fits> | train <model> <fits> | sample <model> <fits> <labevents> <values> "
                         "| tune <model> <fits> <n_trials> <concurrency> | pick <model> <fits> <rank> | selftest")


if __name__ == "__main__":
    sys.stdout.reconfigure(line_buffering=True)  # epoch lines reach train.log as they happen
    command = sys.argv[1] if len(sys.argv) > 1 else ""
    if command == "selftest":
        selftest()
        sys.exit(0)
    try:
        if DEVICE.startswith("cuda"):
            torch.cuda.set_per_process_memory_fraction(0.2)  # GB10 shares memory with the host: an OOM would not fail fast
        main(sys.argv[1:])
        print(f"Arm F {command} complete: yes")
    except Exception:
        # Tracebacks can quote data values: keep them in a file, never on the console.
        with open(os.environ.get("ARMF_ERROR_LOG", "arm_F_error.log"), "w") as fh:
            traceback.print_exc(file=fh)
        print(f"Arm F {command} complete: no")
        sys.exit(1)
