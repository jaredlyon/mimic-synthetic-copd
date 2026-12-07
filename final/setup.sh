#!/bin/bash
# Build the Python environment in .venv and check the R packages. Run once per checkout.
FINAL=$(cd "$(dirname "$0")" && pwd) || exit 1
cd "$FINAL" || exit 1
python3 -m venv .venv || { echo "venv: no"; exit 1; }
.venv/bin/pip install --quiet --upgrade pip || { echo "pip: no"; exit 1; }
.venv/bin/pip install --quiet --index-url https://download.pytorch.org/whl/cu130 torch==2.13.0 || { echo "torch: no"; exit 1; }
.venv/bin/pip install --quiet numpy==2.5.5 pandas==3.1.1 || { echo "numpy/pandas: no"; exit 1; }
echo "python environment: yes"
Rscript -e 'need <- c("dplyr", "readr", "tidyr", "tibble", "vctrs", "lme4", "rpart", "data.table", "ranger", "lubridate")
missing <- setdiff(need, rownames(installed.packages()))
if (length(missing)) { cat("missing R packages:", missing, "\n"); quit(save = "no", status = 1L) }
cat("R packages: yes\n")'
