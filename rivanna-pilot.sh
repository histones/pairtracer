#!/usr/bin/env bash
#SBATCH --job-name=pairtracer
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=6
#SBATCH --mem=16G
#SBATCH --time=02:00:00

# Review account, partition, modules, index and source FASTQs before use.
# Supply absolute paths. RUN_DIR must be new and its parent must exist.
set -euo pipefail
umask 077
: "${SLURM_JOB_ID:?requires a compute allocation}"
: "${SLURMD_NODENAME:?run on an allocated compute node}"
: "${RUN_DIR:?}" "${INDEX:?}" "${RAW_R1:?}" "${RAW_R2:?}"
: "${AUTO_R1:?}" "${AUTO_R2:?}" "${BGI_R1:?}" "${BGI_R2:?}"
: "${BOWTIE2_MODULE:?confirm module}" "${SAMTOOLS_MODULE:?confirm module}"
: "${PAIRTRACER:?absolute path to Linux release binary}"
[[ ${SLURM_CPUS_PER_TASK:-0} -ge 6 ]]
[[ ${COHORT_SIZE:=1000} == 1000 || $COHORT_SIZE == 100000 ]]
[[ -x $PAIRTRACER && $PAIRTRACER == /* && $RUN_DIR == /* && $INDEX == /* ]]
for f in "$RAW_R1" "$RAW_R2" "$AUTO_R1" "$AUTO_R2" "$BGI_R1" "$BGI_R2"; do
    [[ $f == /* && -f $f && -s $f && -r $f ]] || { echo "Unreadable FASTQ: $f" >&2; exit 1; }
done
if [[ -n ${GCC_MODULE:-} ]]; then module load "$GCC_MODULE"; fi
module load "$BOWTIE2_MODULE" "$SAMTOOLS_MODULE"
command -v bowtie2 samtools
ext=bt2
[[ -e $INDEX.1.bt2 ]] || ext=bt2l
pieces=()
for part in 1 2 3 4 rev.1 rev.2; do
    piece="$INDEX.$part.$ext"
    [[ -s $piece && -r $piece ]] || { echo "Missing index piece: $piece" >&2; exit 1; }
    pieces+=("$piece")
done

mkdir -- "$RUN_DIR"
cd -- "$RUN_DIR"
exec >pilot.log 2>&1
mkdir tmp
export TMPDIR="$PWD/tmp"
df -h .
module list
"$PAIRTRACER" --version
bowtie2 --version
samtools --version
stat -- "${pieces[@]}"
sha256sum -- "$PAIRTRACER"
set -x
"$PAIRTRACER" prepare --raw-r1 "$RAW_R1" --raw-r2 "$RAW_R2" \
    --left-r1 "$AUTO_R1" --left-r2 "$AUTO_R2" --left-label auto \
    --right-r1 "$BGI_R1" --right-r2 "$BGI_R2" --right-label bgi \
    --id-mode "${ID_MODE:-literal}" --cohort-size "$COHORT_SIZE" --out-dir inputs
bams=()
for side in left right; do
    r1="inputs/${side}_R1.fq"
    r2="inputs/${side}_R2.fq"
    [[ -f $r1 && -f $r2 ]]
    if [[ ! -s $r1 ]]; then
        [[ ! -s $r2 ]]
        bams+=(EMPTY)
        continue
    fi
    [[ -s $r2 ]]
    bowtie2 --end-to-end --sensitive --seed 0 -t -p 4 \
        -x "$INDEX" -1 "$r1" -2 "$r2" 2>"$side.bowtie2.log" |
        samtools view -b -o "$side.partial.bam" -
    samtools quickcheck -v "$side.partial.bam"
    mv -- "$side.partial.bam" "$side.bam"
    bams+=("$side.bam")
done
"$PAIRTRACER" compare --manifest inputs/cohort.tsv --left-bam "${bams[0]}" \
    --right-bam "${bams[1]}" --anchor-tolerance 10 --min-overlap 0.8 \
    --mapq-threshold 20 --out-dir results
cat results/summary.md
