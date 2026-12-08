#!/usr/bin/env bash
set -euo pipefail

root=$(cd -- "$(dirname -- "${BASH_SOURCE[0]}")/.." && pwd -P)
script="$root/01_snp_calling/call_spark_snps.sh"
tmp=$(mktemp -d)
[[ -n $tmp && -d $tmp ]]
trap 'rm -rf -- "$tmp"' EXIT
mkdir -p "$tmp/bin" "$tmp/reads with spaces"
export PATH="$tmp/bin:$PATH" SPARK_TEST_ARGS="$tmp/sbatch.txt"

cat > "$tmp/bin/bowtie2" <<'EOF'
#!/usr/bin/env bash
set -eu
seen=0
while (($#)); do
    case $1 in
        -S) out=$2; shift ;;
        --very-sensitive-local) seen=1 ;;
    esac
    shift
done
[[ $seen == 1 ]]
printf 'synthetic SAM\n' > "$out"
EOF
cat > "$tmp/bin/inStrain" <<'EOF'
#!/usr/bin/env bash
set -eu
[[ $1 == profile && -s $2 ]]
[[ ${SPARK_TEST_FAIL:-0} == 0 ]] || exit 6
[[ $* == *'--database_mode --skip_mm_profiling --skip_plot_generation'* ]]
while (($#)); do
    if [[ $1 == -o ]]; then mkdir -p "$2/output"; exit; fi
    shift
done
exit 7
EOF
cat > "$tmp/bin/sbatch" <<'EOF'
#!/usr/bin/env bash
set -eu
printf '%s\n' "$@" > "$SPARK_TEST_ARGS"
EOF
chmod +x "$tmp/bin/"*

for name in ref.fna ref.stb ref.{1,2,3,4,rev.1,rev.2}.bt2; do printf 'fixture\n' > "$tmp/$name"; done
fq="$tmp/reads with spaces"
printf 'R1\n' > "$fq/R1.fq"
printf 'R2\n' > "$fq/R2.fq"
{
    printf 'dataset\tsample_id\tread1\tread2\r\n'
    printf 'discovery\tDEMO01\t%s\t%s\r\n' "$fq/R1.fq" "$fq/R2.fq"
    printf 'validation\tDEMO02\t%s\t%s\r\n' "$fq/R1.fq" "$fq/R2.fq"
} > "$tmp/samples.tsv"
args=(--manifest "$tmp/samples.tsv" --reference-fasta "$tmp/ref.fna" --bowtie-index "$tmp/ref"
      --scaffold-to-bin "$tmp/ref.stb" --output-dir "$tmp/out")
bash -n "$script"
bash "$script" submit "${args[@]}" --threads 3 --max-parallel 2
grep -Fxq -- '--array=1-2%2' "$SPARK_TEST_ARGS"
grep -Fxq -- '--job-name=spark_snp_calling' "$SPARK_TEST_ARGS"
grep -Fxq -- '--cpus-per-task=3' "$SPARK_TEST_ARGS"
bash "$script" run "${args[@]}" --task 1
[[ -d $tmp/out/discovery/DEMO01.IS/output ]]
if SPARK_TEST_FAIL=1 bash "$script" run "${args[@]}" --task 2; then exit 1; fi
[[ ! -e $tmp/out/validation/DEMO02.IS ]]
find "$tmp/out/work" -name DEMO02.sam | grep -q .
SLURM_ARRAY_TASK_ID=2 bash "$script" run "${args[@]}"
[[ -d $tmp/out/validation/DEMO02.IS/output ]]
if bash "$script" run "${args[@]}" --task 2; then exit 1; fi
printf 'SPARK SNP calling smoke tests passed.\n'
