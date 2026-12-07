F=/srv/project/runs/arm_F/main
W=${ARMF_WORK:-$F}
P=${ARMF_P:-/srv/project/runs/inputs/deid}
S="/srv/project/R Scripts"
SHARED_U=/srv/project/runs/utility
U=$W/utility
PY=$F/py.sh
SCRIPT=$F/arm_F_ml_synthetic_copd.py
# Offset hybrids (fits/<m>1/hparams.json = {"offset": true}). The earlier 4-arm run, archived in
# utility/prev_20261119_final_4arm, used ARMS="Fvae Fvae0 Ftf Ftf0". Fdiff failed the fake-data gate in every variant.
ARMS=${ARMS:-"Fvae1 Ftf1"}
LINK_SHARED=${ARMF_LINK_SHARED:-1}
# Settings of the all-gates run: E patient fix on, raw-scale path calibration, dithered coefficient calibration (8 passes).
export SERIES_FIX=${SERIES_FIX:-2} CALIBRATE_ITER=${CALIBRATE_ITER:-8} PATH_FIX=${PATH_FIX:-1} PATH_JITTER=${PATH_JITTER:-0.25}
export RESYNTH_BY_COPD=${RESYNTH_BY_COPD:-1} COUNT_SHRINK=${COUNT_SHRINK:-1} E_CALIBRATE_ITER=${E_CALIBRATE_ITER:-4}
