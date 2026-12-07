#!/bin/bash
# Run the Arm F venv's Python with the container's CPU list made consistent.
# lxcfs shows 16 CPUs numbered 0-15 in /proc/cpuinfo, while /sys lists 20 with gaps; torch's CPU probe then aborts
# with "malloc(): corrupted top size". A private user+mount namespace masks the /sys lists to match.
# shortcut: masks /sys per process; drop this wrapper once groupproj's limits.cpu is a contiguous range.
mask=$(mktemp) || exit 1
trap 'rm -f "$mask"' EXIT
printf '0-%d\n' "$(( $(grep -c '^processor' /proc/cpuinfo) - 1 ))" > "$mask"
unshare -rm sh -c 'for f in online present possible; do mount --bind "$0" "/sys/devices/system/cpu/$f" || exit 1; done
exec /home/jlyon/venvs/armf/bin/python "$@"' "$mask" "$@"
