#!/bin/bash
# Re-plot the MID1 zoom panel (right-hand panel of the CLCN4/MID1 figure) at a
# chosen y-axis maximum, to make the peaks taller.
#
# Why this script exists: run_requested_five_track_loci.sh sets max_value
# automatically to 1.05 x the maximum signal in the region, which for this locus
# gives 5.209 (AR) and 3.298 (H3K27Ac). The published panel uses 1.5 and 1.4,
# i.e. the scales were lowered by hand and never written back to the .ini.
# Here they are arguments, so the scale can be tuned without editing anything.
#
# Usage:
#   ./replot_MID1_zoom_rescaled.sh                 # sweep of candidate scales
#   AR_MAX=0.8 K27_MAX=0.7 ./replot_MID1_zoom_rescaled.sh   # one specific pair
#
# Env overrides: REGION PAD_PCT WIDTH HEIGHT AR_MAX K27_MAX OUT_DIR
#
# Run on O2:  conda activate pygenometracks && ./replot_MID1_zoom_rescaled.sh

set -euo pipefail
SCRIPT_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
BW_DIR="$(cd "${SCRIPT_DIR}/.." && pwd)"

# bigWigs: O2 scratch if present, otherwise the local copies
O2_BW="${PROJECT_ROOT}/re-plot_BW_tracks"
[[ -d "${O2_BW}" ]] && SRC="${O2_BW}" || SRC="${BW_DIR}"

TRACK1="${SRC}/FL_DHT_VCaP.wig.bw"            # AR  DHT
TRACK2="${SRC}/FL_Enza_VCaP.wig.bw"           # AR  Enz
TRACK3="${SRC}/VCaP+48hEnz.wig.bw"            # H3K27Ac Enz 48 h
TRACK4="${SRC}/VCaP+48hEnz+6hDHT.wig.bw"      # H3K27Ac DHT 6 h
TRACK5="${SRC}/VCaP+48hEnz+24hDHT.wig.bw"     # H3K27Ac DHT 24 h

REGION="${REGION:-chrX:10800886-10964646}"
PAD_PCT="${PAD_PCT:-10}"        # the original script padded 10%; 0 = exact region
WIDTH="${WIDTH:-8}"             # original used 16 (full page); 8 = half width
HEIGHT="${HEIGHT:-0.9}"         # per-track height; original 1.2
OUT_DIR="${OUT_DIR:-${SCRIPT_DIR}/output_MID1_zoom_rescaled}"
mkdir -p "${OUT_DIR}"

for f in "${TRACK1}" "${TRACK2}" "${TRACK3}" "${TRACK4}" "${TRACK5}"; do
  [[ -f "${f}" ]] || { echo "Missing bigWig: ${f}" >&2; exit 1; }
done

chr="${REGION%%:*}"; se="${REGION#*:}"; start="${se%-*}"; end="${se#*-}"
pad=$(( (end - start) * PAD_PCT / 100 ))
ds=$(( start - pad )); (( ds < 0 )) && ds=0
de=$(( end + pad ))
DISPLAY="${chr}:${ds}-${de}"
echo "Plotting ${DISPLAY}  (requested ${REGION}, pad ${PAD_PCT}%)"

# report what is actually in the window, so the scale can be chosen on evidence
python3 - "$chr" "$ds" "$de" "$TRACK1" "$TRACK2" "$TRACK3" "$TRACK4" "$TRACK5" <<'PY'
import math, sys
try:
    import pyBigWig
except ImportError:
    sys.exit(0)
chrom, s, e = sys.argv[1], int(sys.argv[2]), int(sys.argv[3])
names = ["AR DHT", "AR Enz", "K27 Enz48h", "K27 DHT6h", "K27 DHT24h"]
print(f"{'track':<12}{'max':>9}{'99.9 pct':>11}{'99 pct':>9}")
for name, path in zip(names, sys.argv[4:]):
    bw = pyBigWig.open(path)
    v = [x for x in bw.values(chrom, s, e) if x is not None and not math.isnan(x)]
    bw.close()
    if not v:
        print(f"{name:<12}{'no data':>9}"); continue
    v.sort()
    q = lambda p: v[min(len(v) - 1, int(len(v) * p))]
    print(f"{name:<12}{v[-1]:>9.2f}{q(0.999):>11.2f}{q(0.99):>9.2f}")
PY

write_ini () {   # $1 ini path  $2 AR max  $3 K27 max
  : > "$1"
  local i=1
  for spec in "${TRACK1}|#e36b8b|$2" "${TRACK2}|#e36b8b|$2" \
              "${TRACK3}|#1b5f57|$3" "${TRACK4}|#1b5f57|$3" "${TRACK5}|#1b5f57|$3"; do
    IFS='|' read -r file color vmax <<< "${spec}"
    cat >> "$1" <<EOF
[track${i}]
file = ${file}
title =
height = ${HEIGHT}
color = ${color}
file_type = bigwig
nans_to_zeros = true
summary_method = mean
min_value = 0
max_value = ${vmax}

EOF
    i=$((i + 1))
  done
}

render () {   # $1 tag  $2 AR max  $3 K27 max
  local ini="${OUT_DIR}/MID1_zoom_AR${2}_K27${3}.tracks.ini"
  write_ini "${ini}" "$2" "$3"
  for ext in pdf png; do
    pyGenomeTracks --tracks "${ini}" --region "${DISPLAY}" \
      --dpi 300 --fontSize 11 --trackLabelFraction 0.02 --width "${WIDTH}" \
      --outFileName "${OUT_DIR}/MID1_zoom_AR${2}_K27${3}.${ext}"
  done
  echo "  wrote MID1_zoom_AR${2}_K27${3}.pdf / .png   ${1}"
}

if [[ -n "${AR_MAX:-}" && -n "${K27_MAX:-}" ]]; then
  render "custom" "${AR_MAX}" "${K27_MAX}"
else
  echo "No AR_MAX/K27_MAX given - rendering a sweep to compare:"
  render "as published"      1.5 1.4
  render "peaks ~1.5x taller" 1.0 0.9
  render "peaks ~2x taller"   0.75 0.7
  render "peaks ~3x taller"   0.5 0.45
fi
echo "Output: ${OUT_DIR}"
