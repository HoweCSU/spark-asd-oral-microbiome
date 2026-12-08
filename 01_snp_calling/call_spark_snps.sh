#!/usr/bin/env bash
set -euo pipefail

usage() {
    cat <<'EOF'
Usage: call_spark_snps.sh {submit|run} --manifest FILE --reference-fasta FILE \
       --bowtie-index PREFIX --scaffold-to-bin FILE --output-dir DIR [options]

The manifest is a tab-delimited file with the header:
  dataset<TAB>sample_id<TAB>read1<TAB>read2
Datasets are discovery or validation. Use absolute paths for both FASTQs.

  submit              Submit one Slurm array task per manifest row.
  run                 Process one row, using --task or SLURM_ARRAY_TASK_ID.
  --task N            One-based data row, excluding the header (run only).
  --threads N         Threads per task (default 5 or SLURM_CPUS_PER_TASK).
  --max-parallel N    Maximum concurrent Slurm tasks (default 40).
  --qos NAME          Optional Slurm QoS, set by the user for their cluster.
  -h, --help          Show this help message.

Activate an environment containing Bowtie2 and inStrain before running.
EOF
}

die() { printf 'Error: %s\n' "$*" >&2; exit 1; }
positive_integer() { [[ $1 =~ ^[1-9][0-9]*$ ]]; }

mode=${1:-}
case $mode in
    -h|--help) usage; exit 0 ;;
    submit|run) shift ;;
    *) usage >&2; exit 2 ;;
esac

manifest= reference= index= stb= out= task= qos=
threads=${SLURM_CPUS_PER_TASK:-5}
max_parallel=40
while (($#)); do
    case $1 in
        -h|--help) usage; exit 0 ;;
        --manifest|--reference-fasta|--bowtie-index|--scaffold-to-bin|--output-dir|--task|--threads|--max-parallel|--qos)
            (($# >= 2)) && [[ -n $2 && $2 != --* ]] || die "Missing value for $1"
            case $1 in
                --manifest) manifest=$2 ;;
                --reference-fasta) reference=$2 ;;
                --bowtie-index) index=$2 ;;
                --scaffold-to-bin) stb=$2 ;;
                --output-dir) out=$2 ;;
                --task) task=$2 ;;
                --threads) threads=$2 ;;
                --max-parallel) max_parallel=$2 ;;
                --qos) qos=$2 ;;
            esac
            shift 2 ;;
        *) die "Unknown argument: $1" ;;
    esac
done

[[ -n $manifest && -n $reference && -n $index && -n $stb && -n $out ]] || die 'Missing a required input. See --help.'
for f in "$manifest" "$reference" "$stb"; do [[ -r $f && -s $f ]] || die "Missing or empty input: $f"; done
if [[ -s ${index}.1.bt2 ]]; then index_extension=bt2
elif [[ -s ${index}.1.bt2l ]]; then index_extension=bt2l
else die "Bowtie2 index not found: $index"; fi
for component in 1 2 3 4 rev.1 rev.2; do
    [[ -r ${index}.${component}.${index_extension} && -s ${index}.${component}.${index_extension} ]] || die "Incomplete Bowtie2 index: ${index}.${component}.${index_extension}"
done
positive_integer "$threads" || die '--threads must be a positive integer.'
positive_integer "$max_parallel" || die '--max-parallel must be a positive integer.'
mkdir -p -- "$out"
out=$(cd -- "$out" && pwd -P)
export LC_ALL=C

if [[ $mode == submit ]]; then
    [[ -z $task ]] || die 'Use --task only with run.'
    command -v sbatch >/dev/null || die 'sbatch is not available.'
    n=$(awk -F '\t' '
        { sub(/\r$/, "") }
        NR == 1 { if ($0 != "dataset\tsample_id\tread1\tread2") bad=1; next }
        NF != 4 || $1 !~ /^(discovery|validation)$/ || $2 !~ /^[A-Za-z0-9][A-Za-z0-9._-]*$/ || $3 !~ /^\// || $4 !~ /^\// || $3 == $4 {bad=1; next}
        seen[$2]++ {bad=1}
        END {if (bad || NR < 2) exit 1; print NR - 1}
    ' "$manifest") || die 'Invalid manifest: check the header, unique sample IDs, dataset labels and absolute mate paths.'
    absolute() { local parent; parent=$(cd -- "$(dirname -- "$1")" && pwd -P); printf '%s/%s\n' "$parent" "$(basename -- "$1")"; }
    mkdir -p -- "$out/logs"
    options=(--job-name=spark_snp_calling --array="1-${n}%${max_parallel}" --cpus-per-task="$threads"
             --output="$out/logs/spark_%A_%a.out" --error="$out/logs/spark_%A_%a.err" --export=ALL)
    [[ -z $qos ]] || options+=(--qos="$qos")
    sbatch "${options[@]}" "$(absolute "${BASH_SOURCE[0]}")" run \
        --manifest "$(absolute "$manifest")" --reference-fasta "$(absolute "$reference")" \
        --bowtie-index "$(absolute "$index")" --scaffold-to-bin "$(absolute "$stb")" \
        --output-dir "$out" --threads "$threads"
    exit
fi

task=${task:-${SLURM_ARRAY_TASK_ID:-}}
positive_integer "$task" || die 'Set --task or SLURM_ARRAY_TASK_ID to a positive integer.'
for tool in bowtie2 inStrain; do command -v "$tool" >/dev/null || die "Not in PATH: $tool"; done
row=$(awk -F '\t' -v n="$task" '
    { sub(/\r$/, "") }
    NR == 1 && $0 != "dataset\tsample_id\tread1\tread2" { exit 1 }
    NR == n + 1 { if (NF != 4 || $3 !~ /^\// || $4 !~ /^\// || $3 == $4) exit 1; print; exit }
' "$manifest") || die "Invalid manifest header or row: $task"
[[ -n $row ]] || die "Manifest has no data row $task."
IFS=$'\t' read -r dataset sample_id read1 read2 <<< "$row"
[[ $dataset == discovery || $dataset == validation ]] || die "Invalid dataset at row $task."
[[ $sample_id =~ ^[A-Za-z0-9][A-Za-z0-9._-]*$ ]] || die "Invalid sample ID at row $task."
for f in "$read1" "$read2"; do [[ -r $f && -s $f ]] || die "Missing or empty FASTQ: $f"; done

mkdir -p -- "$out/$dataset" "$out/work"
profile="$out/$dataset/$sample_id.IS"
[[ ! -e $profile && ! -L $profile ]] || die "Output already exists: $profile"
work=$(mktemp -d -- "$out/work/spark_${dataset}_${sample_id}.XXXXXX")
sam="$work/$sample_id.sam"
tmp_profile="$work/$sample_id.IS"
printf 'Processing SPARK %s sample %s (row %s).\n' "$dataset" "$sample_id" "$task"

bowtie2 -x "$index" -1 "$read1" -2 "$read2" -S "$sam" --threads "$threads" --very-sensitive-local \
    || die "Bowtie2 failed; retained work directory: $work"
inStrain profile "$sam" "$reference" -o "$tmp_profile" -p "$threads" -s "$stb" \
    --database_mode --skip_mm_profiling --skip_plot_generation \
    || die "inStrain failed; retained work directory: $work"
[[ -d $tmp_profile ]] || die "inStrain did not write a profile; retained work directory: $work"
mv -T -n -- "$tmp_profile" "$profile"
[[ ! -e $tmp_profile ]] || die "Output appeared during profiling; retained work directory: $work"
rm -f -- "$sam" "$work/$sample_id.bam" "$work/$sample_id.sorted.bam" "$work/$sample_id.sorted.bam.bai"
rmdir -- "$work" 2>/dev/null || printf 'Additional intermediates retained in %s.\n' "$work" >&2
printf 'Completed SPARK %s sample %s: %s\n' "$dataset" "$sample_id" "$profile"
