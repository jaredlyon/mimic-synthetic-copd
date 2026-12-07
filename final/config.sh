# Settings for every shell script in this folder (sourced, not run). Generator settings are constants in the
# R and Python files; these are inputs, outputs, seeds and run sizes, including fresh round-3 validation/privacy seeds.
FINAL=$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)
DATA_CSV=${DATA_CSV:-/srv/project/Data/SmallCopd.csv}  # raw extract (real data; never leaves the box)
OUT=${OUT:-$FINAL/out}                                  # all outputs; untracked by git
SCHEME=${SCHEME:-fine}                                  # fine: 6 race groups x 6 age bands; k5: the earlier arms' coding
ENGINES=${ENGINES:-"tf vae"}                            # stage-2 engines run in validation
FINAL_ENGINE=tf                                         # released engine; current code: fixed on round-3 dev 50 before any fresh result. From the next cycle the GATE.md engine rule applies
GATE_SET=${GATE_SET:-fresh}                             # validation set required by the release gate
REPS=${REPS:-50}                                        # validation replicates
PAR=${PAR:-4}                                           # replicates in parallel
RELEASE_SEED=20261207                                   # the released dataset's seed, fixed in advance
DEV_SEED_BASE=20260507                                  # replicate r uses base + r; dev = where fixes are debugged
CONFIRM_SEED_BASE=720261100                             # run once for the reported numbers
RESERVE_SEED_BASE=920261200                             # reported instead if anything changes after confirm
FRESH_SEED_BASE=1120261300                              # never run before round 3; the headline set
CYCLE1_SEED_BASE=1320261400                             # first generator-cycle headline set
CYCLE2_SEED_BASE=1520261500                             # second generator-cycle headline set
# Privacy bases 29000 and 39000 are reserved for cycle1 and cycle2.
PRIVACY_SEED_BASE=${PRIVACY_SEED_BASE:-9000}             # 9000: existing folds; 19000: round-3 headline folds
TRAIN_DEVICE=${TRAIN_DEVICE:-auto}                      # auto (cuda when available) or cpu/cuda
PY=$FINAL/py.sh
export SCHEME TRAIN_DEVICE PRIVACY_SEED_BASE

# Run a training command on TRAIN_DEVICE.
train_env() { if [ "$TRAIN_DEVICE" = auto ]; then "$@"; else STAGE2_DEVICE=$TRAIN_DEVICE "$@"; fi; }

# Seed base of a validation set name; empty for an unknown name.
seed_base() { case $1 in dev) echo "$DEV_SEED_BASE" ;; confirm) echo "$CONFIRM_SEED_BASE" ;; reserve) echo "$RESERVE_SEED_BASE" ;; fresh) echo "$FRESH_SEED_BASE" ;; cycle1) echo "$CYCLE1_SEED_BASE" ;; cycle2) echo "$CYCLE2_SEED_BASE" ;; esac; }
