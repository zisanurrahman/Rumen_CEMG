#!/bin/bash
# =============================================================================
# 10b_novelty_rug.sh - novelty of the 412 representatives vs Hungate1000, Anderson, MGnify and RUG
# -----------------------------------------------------------------------------
# fastANI (ANI >= 95, drep_3.5.0 container) against each reference set, including RUG (Stewart et al.
# 2019, 4,941 MAGs). Also emits a match column gated on aligned fraction >= 50%, computed from
# fastANI's mapped-fragment fraction.
# In-house isolate genomes are not used as references.
#
#SBATCH --account=YOUR_ACCOUNT
#SBATCH --cpus-per-task=32
#SBATCH --mem=64G
#SBATCH --time=16:00:00
#SBATCH --job-name=novelty_v2_rug
#SBATCH --output=${PROJECT_DIR}/logs/novelty_%x_%j.out
#SBATCH --error=${PROJECT_DIR}/logs/novelty_%x_%j.err
set -uo pipefail
source ${PROJECT_DIR}/scripts/00_setup_paths.sh
THREADS="${SLURM_CPUS_PER_TASK:-32}"
ANI_CUT=95.0
AF_CUT=0.50
REPS="${CATALOG}/representatives_final"
OUT="${CATALOG}/novelty_v2"
NF="${CATALOG}/novelty_final"                 # reference lists (hungate/anderson/mgnify)
RUG_TAR="${SCRATCH_BASE}/quality_benchmark/rug/rug2.tar.gz"
RUG_DIR="${SCRATCH_BASE}/novelty_refs/rug"    # persistent extracted RUG
mkdir -p "$OUT" "$RUG_DIR"
ensure_apptainer

log_line "=== novelty v2 (reps vs hungate+anderson+mgnify+RUG); fastANI ANI>=${ANI_CUT} ==="

# ---- query ----
NQ=$(ls "${REPS}"/*.fa 2>/dev/null | wc -l)
[[ "$NQ" -eq 412 ]] || log_line "WARN: expected 412 reps, found $NQ"
ls "${REPS}"/*.fa > "${OUT}/query.txt"
log_line "query reps: $NQ"

# ---- RUG extract (idempotent) ----
NRUG=$(ls "${RUG_DIR}"/*.fa 2>/dev/null | wc -l)
if [[ "$NRUG" -lt 4900 ]]; then
  log_line "extracting RUG ./mags subtree from tarball (32GB) ..."
  STAGE="${SLURM_TMPDIR:-/tmp}/rugx"; mkdir -p "$STAGE"
  tar xzf "$RUG_TAR" -C "$STAGE" ./mags || die "RUG tar extract failed"
  NGZ=$(find "$STAGE/mags" -name '*.fa.gz' | wc -l); log_line "extracted $NGZ .fa.gz"
  [[ "$NGZ" -gt 4000 ]] || die "RUG extract too few ($NGZ)"
  find "$STAGE/mags" -name '*.fa.gz' -print0 | xargs -0 -P "$THREADS" -n 50 gunzip
  find "$STAGE/mags" -name '*.fa' -exec mv -t "${RUG_DIR}/" {} + || die "RUG move failed"
  NRUG=$(ls "${RUG_DIR}"/*.fa 2>/dev/null | wc -l)
fi
log_line "RUG genomes ready: $NRUG"

# ---- ref lists ----
cp -f "${NF}/ref_hungate.txt"  "${OUT}/ref_hungate.txt"
cp -f "${NF}/ref_anderson.txt" "${OUT}/ref_anderson.txt"
cp -f "${NF}/ref_mgnify.txt"   "${OUT}/ref_mgnify.txt"
ls "${RUG_DIR}"/*.fa > "${OUT}/ref_rug.txt"
SETS="hungate anderson mgnify rug"
for s in $SETS; do log_line "  ref ${s}: $(wc -l < "${OUT}/ref_${s}.txt")"; done

container_preflight "${C_DREP}" "${REPS}" "${RUG_DIR}"

# ---- fastANI per set ----
for s in $SETS; do
  if [[ -s "${OUT}/fastani_${s}.tsv" ]]; then log_line "fastani_${s} exists, skip"; continue; fi
  log_line "--- fastANI vs ${s} ---"
  app "${C_DREP}" fastANI --ql "${OUT}/query.txt" --rl "${OUT}/ref_${s}.txt" \
      -o "${OUT}/fastani_${s}.tsv" -t "${THREADS}" || die "fastANI ${s} failed"
  log_line "  rows: $(wc -l < "${OUT}/fastani_${s}.tsv")"
done

# ---- novelty calls (ANI only) + AF>=50 sensitivity ----
module load scipy-stack/2024a 2>/dev/null || true
python3 - "$OUT" "$ANI_CUT" "$AF_CUT" "$REPS" "$SETS" <<'PY'
import sys, os, glob, collections
out, cut, afcut, repsdir, sets = sys.argv[1], float(sys.argv[2]), float(sys.argv[3]), sys.argv[4], sys.argv[5].split()
reps = [os.path.basename(p) for p in glob.glob(os.path.join(repsdir, "*.fa"))]
N = len(reps)
best = {s: {} for s in sets}   # set -> query -> (ani, ref, af)
for s in sets:
    f = os.path.join(out, f"fastani_{s}.tsv")
    if not os.path.exists(f): continue
    for line in open(f):
        p = line.rstrip("\n").split("\t")
        if len(p) < 5: continue
        q = os.path.basename(p[0]); ani = float(p[2])
        af = float(p[3])/float(p[4]) if float(p[4]) else 0.0
        if q not in best[s] or ani > best[s][q][0]:
            best[s][q] = (ani, os.path.basename(p[1]), af)
hdr = ["representative"]
for s in sets: hdr += [f"{s}_bestANI", f"{s}_bestref", f"{s}_AF", f"{s}_match", f"{s}_match_af50"]
hdr += ["novel_overall", "novel_overall_af50"]
per_set = collections.Counter(); per_set_af = collections.Counter()
novel = 0; novel_af = 0
rows = []
for r in sorted(reps):
    row = [r]; anym = False; anym_af = False
    for s in sets:
        if r in best[s]:
            ani, ref, af = best[s][r]
            m = ani >= cut; m_af = m and af >= afcut
            row += [f"{ani:.2f}", ref, f"{af:.3f}", "Y" if m else "N", "Y" if m_af else "N"]
            if m: per_set[s]+=1; anym=True
            if m_af: per_set_af[s]+=1; anym_af=True
        else:
            row += ["NA","NA","NA","N","N"]
    row += ["N" if anym else "Y", "N" if anym_af else "Y"]
    if not anym: novel += 1
    if not anym_af: novel_af += 1
    rows.append(row)
with open(os.path.join(out, "novelty_per_rep_v2.tsv"), "w") as fh:
    fh.write("\t".join(hdr)+"\n")
    for row in rows: fh.write("\t".join(row)+"\n")
summ = os.path.join(out, "NOVELTY_V2_SUMMARY.txt")
with open(summ, "w") as s:
    s.write("Rumen CEMG novelty v2 — 412 reps vs Hungate+Anderson+MGnify+RUG (fastANI)\n")
    s.write(f"reference genomes: " + ", ".join(f"{k}={len(best[k])}q-matched" for k in sets) + "\n\n")
    s.write(f"ANI>=95% match (method identical to v1):\n")
    for k in sets: s.write(f"  vs {k:9s}: {per_set[k]:3d} matched | {N-per_set[k]:3d} novel-vs-set\n")
    s.write(f"  NOVEL OVERALL (no >=95% ANI match in ANY set): {novel} / {N}  ({100*novel/N:.1f}%)\n\n")
    s.write(f"SENSITIVITY — ANI>=95% AND aligned-fraction>=50% (stricter, analysis plan's AF intent):\n")
    for k in sets: s.write(f"  vs {k:9s}: {per_set_af[k]:3d} matched | {N-per_set_af[k]:3d} novel-vs-set\n")
    s.write(f"  NOVEL OVERALL (AF>=50 gate): {novel_af} / {N}  ({100*novel_af/N:.1f}%)\n")
print(open(summ).read())
PY
log_line "=== novelty v2 DONE — see ${OUT}/novelty_per_rep_v2.tsv ==="
touch "${OUT}/.done_v2"
