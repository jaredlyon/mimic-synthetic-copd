#!/bin/bash
# Run the folder's Python (.venv, built by setup.sh; STAGE2_PYTHON overrides) with a consistent CPU list.
# In the groupproj container lxcfs shows 16 CPUs numbered 0-15 in /proc/cpuinfo while /sys lists 20 with gaps, and
# torch's CPU probe then aborts with "malloc(): corrupted top size". A private user+mount namespace masks the /sys lists.
# shortcut: masks /sys per process; drop the namespace branch once the container's limits.cpu is a contiguous range.
FINAL=$(cd "$(dirname "$0")" && pwd) || exit 1
PYTHON=${STAGE2_PYTHON:-$FINAL/.venv/bin/python}
n=$(grep -c '^processor' /proc/cpuinfo)
if [ "$(cat /sys/devices/system/cpu/possible 2>/dev/null)" = "0-$((n - 1))" ]; then
  exec "$PYTHON" "$@"
fi
mask=$(mktemp) || exit 1
trap 'rm -f "$mask"' EXIT
printf '0-%d\n' "$((n - 1))" > "$mask"
unshare -rm sh -c 'for f in online present possible; do mount --bind "$0" "/sys/devices/system/cpu/$f" || exit 1; done
py=$1; shift; exec "$py" "$@"' "$mask" "$PYTHON" "$@"
