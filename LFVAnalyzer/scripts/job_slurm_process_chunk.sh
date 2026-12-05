#!/bin/bash

#SBATCH -J LFV_proc
#SBATCH -p high_cpu
#SBATCH -N 1
#SBATCH --output=/dev/null
#SBATCH --error=/dev/null
#SBATCH --open-mode=append
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=1
#SBATCH --mem=2gb
#SBATCH --comment python
#SBATCH --time 15:00:00
#SBATCH --hint=compute_bound

if [ "$#" -lt 2 ]; then
    echo "Usage: $0 <chunk_tsv_or_list> <workdir> [skip_existing=1]"
    exit 1
fi

manifest="$1"
workdir="$2"
skip_existing="${3:-1}"

if [[ "${manifest}" == *.list ]]; then
    if [ -z "${SLURM_ARRAY_TASK_ID:-}" ]; then
        echo "[ERROR] Array task list provided (${manifest}) without SLURM_ARRAY_TASK_ID"
        exit 1
    fi
    chunk_tsv=$(sed -n "$((SLURM_ARRAY_TASK_ID + 1))p" "${manifest}")
    if [ -z "${chunk_tsv}" ] || [ ! -f "${chunk_tsv}" ]; then
        echo "[ERROR] Missing chunk TSV for SLURM_ARRAY_TASK_ID=${SLURM_ARRAY_TASK_ID} in ${manifest}"
        exit 1
    fi
else
    chunk_tsv="${manifest}"
fi

if [ ! -f "${chunk_tsv}" ]; then
    echo "[ERROR] Chunk TSV not found: ${chunk_tsv}"
    exit 1
fi

cd "${workdir}" || exit 1
#source /cvmfs/sft.cern.ch/lcg/views/LCG_103/x86_64-centos7-gcc12-opt/setup.sh  # Run2 UL (CentOS7)
#source /cvmfs/sft.cern.ch/lcg/views/LCG_105/x86_64-el9-gcc12-opt/setup.sh      # Run3 early (EL9)
source /cvmfs/sft.cern.ch/lcg/views/LCG_108/x86_64-el9-gcc15-opt/setup.sh       # Run3 current (EL9)

n_total=0
n_ok=0
n_skip=0
n_fail=0

while IFS=$'\t' read -r year ch indir outpath outfile logdir syst mode_flag || [ -n "${year}" ]; do
    [ -z "${year}" ] && continue
    case "${year}" in
        \#*) continue ;;
    esac

    n_total=$((n_total + 1))
    mkdir -p "${outpath}" "${logdir}"

    outroot="${outpath}/${outfile}"
    logfile="${logdir}/${outfile%%root}log"

    if [ "${skip_existing}" -eq 1 ] && [ -s "${outroot}" ]; then
        echo "[SKIP] Existing non-empty output: ${outroot}"
        n_skip=$((n_skip + 1))
        continue
    fi

    if [[ "${indir}" == *.root ]]; then
        py_script="scripts/processonefile.py"
    else
        py_script="scripts/processonedataset.py"
    fi

    if [ "${mode_flag}" = "NONE" ] || [ -z "${mode_flag}" ]; then
        echo "python ${py_script} -Y $year -C ${ch} -S ${syst} -I $indir -O ${outroot} 2>&1 | tee ${logfile}"
        python "${py_script}" -Y "$year" -C "${ch}" -S "${syst}" -I "$indir" -O "${outroot}" < /dev/null 2>&1 | tee "${logfile}"
        rc=${PIPESTATUS[0]}
    elif [ "${mode_flag}" = "--ff" ]; then
        echo "python ${py_script} -Y $year -C ${ch} -S ${syst} -I $indir -O ${outroot} --ff 2>&1 | tee ${logfile}"
        python "${py_script}" -Y "$year" -C "${ch}" -S "${syst}" -I "$indir" -O "${outroot}" --ff < /dev/null 2>&1 | tee "${logfile}"
        rc=${PIPESTATUS[0]}
    else
        echo "python ${py_script} -Y $year -C ${ch} -S ${syst} -I $indir -O ${outroot} -M ${mode_flag} 2>&1 | tee ${logfile}"
        python "${py_script}" -Y "$year" -C "${ch}" -S "${syst}" -I "$indir" -O "${outroot}" -M "${mode_flag}" < /dev/null 2>&1 | tee "${logfile}"
        rc=${PIPESTATUS[0]}
    fi

    if [ "${rc}" -eq 0 ] && [ -s "${outroot}" ]; then
        n_ok=$((n_ok + 1))
    else
        echo "[FAIL] Process failed (rc=${rc}): ${outroot}"
        rm -f "${outroot}"
        n_fail=$((n_fail + 1))
    fi
done < "${chunk_tsv}"

echo "[SUMMARY] total=${n_total} ok=${n_ok} skipped=${n_skip} failed=${n_fail}"
if [ "${n_fail}" -ne 0 ]; then
    exit 1
fi
exit 0
