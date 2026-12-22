#!/bin/bash
#SBATCH -p short -c 1 -N 1 -t 0-00:20 --mem=4G
#SBATCH -o output_%j.out -e error_%j.err
#
# Figure 8C - RNA Pol II ChIP-seq (GSE55062) at A(I)/R(I) and A(II)/R(II).
#
# Same design and same parameters as the original jobs; the ONLY change is that
# the A(II)/R(II) job now receives the 24-hour BEDs. The original passed
# AR_activated_6h.bed / AR_repressed_6h.bed to BOTH jobs, so the "A(II)/R(II)"
# panel was A(I)/R(I) data: the two .gz files were byte-identical bar 2 bytes,
# the sorted BEDs were md5-identical, and both matrix headers recorded
#   group_labels: ['AR_activated_6h.bed','AR_repressed_6h.bed']
#   group_boundaries: [0, 2723, 3236]
#
# Both panels are rerun so they come from one identical pipeline.
# Kept exactly as before: reference-point center, -b 2000 -a 2000,
# --skipZeros --missingDataAsZero, same two bigWigs, unstranded (ChIP-seq).
#
# bigWigs: GSM1328964 = VEH/DHT-negative ("Ctr"), GSM1328965 = VEH/DHT-positive
# ("DHT"). VEH means no JQ1/MDV/BIC; drug arms GSM1328966-68 are not used.

module load conda/miniforge3
conda activate deeptools

BED=${PROJECT_ROOT}/bed
BW=${PROJECT_ROOT}/RNAPol
S="${BW}/GSM1328964_VcaP_RNAPII_VEH_DHTn_yes_1.bw ${BW}/GSM1328965_VcaP_RNAPII_VEH_DHTp_yes_1.bw"

for f in AR_activated_6h AR_repressed_6h AR_activated_24h AR_repressed_24h; do
  [ -s "${BED}/${f}.bed" ] || { echo "MISSING ${BED}/${f}.bed"; exit 1; }
done

# ---- A(I) / R(I)  (unchanged from the original, rerun for consistency)
computeMatrix reference-point --referencePoint center -b 2000 -a 2000 \
  -R ${BED}/AR_activated_6h.bed ${BED}/AR_repressed_6h.bed \
  -S ${S} --skipZeros --missingDataAsZero \
  -o RNApol_AI_RI_GSE55062.gz \
  --outFileNameMatrix RNApol_AI_RI_GSE55062gz.tab \
  --outFileSortedRegions RNApol_AI_RI_GSE55062.bed

# ---- A(II) / R(II)  (THE FIX: 24-hour BEDs)
computeMatrix reference-point --referencePoint center -b 2000 -a 2000 \
  -R ${BED}/AR_activated_24h.bed ${BED}/AR_repressed_24h.bed \
  -S ${S} --skipZeros --missingDataAsZero \
  -o RNApol_AII_RII_GSE55062.gz \
  --outFileNameMatrix RNApol_AII_RII_GSE55062gz.tab \
  --outFileSortedRegions RNApol_AII_RII_GSE55062.bed

python - <<'PY'
import gzip, json, sys
ok = True
for f, want in (('RNApol_AI_RI_GSE55062.gz', '6h'),
                ('RNApol_AII_RII_GSE55062.gz', '24h')):
    d = json.loads(gzip.open(f, 'rt').readline().lstrip('@'))
    good = all(want in g for g in d['group_labels'])
    ok &= good
    print(f"{f}\n  group_labels     {d['group_labels']}\n"
          f"  group_boundaries {d['group_boundaries']}\n"
          f"  expects {want} regions -> {'OK' if good else 'WRONG BEDS'}")
print("\nA(I) 2,723 + R(I) 513 ; A(II) 4,440 + R(II) 1,277 before --skipZeros")
sys.exit(0 if ok else 1)
PY
