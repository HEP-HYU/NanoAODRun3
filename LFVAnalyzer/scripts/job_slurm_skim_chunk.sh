#!/bin/bash

#SBATCH -J LFV_skim
#SBATCH -p high_cpu,cpu,gpu -x gpu-0-1
#SBATCH -N 1
#SBATCH --output=/dev/null
#SBATCH --error=/dev/null
#SBATCH --open-mode=append
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=1
#SBATCH --mem=1gb
#SBATCH --comment python
#SBATCH --time 06:00:00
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

export X509_USER_PROXY="$HOME/proxy/x509up"
echo "Using proxy at: $X509_USER_PROXY"
/opt/ohpc/pub/voms/voms-proxy-info --all || true

export XRD_CONNECTIONRETRY=10
export XRD_REQUESTTIMEOUT=300
export XRD_STREAMTIMEOUT=300
export XRD_REDIRECTLIMIT=16

cd "${workdir}" || exit 1
#source /cvmfs/sft.cern.ch/lcg/views/LCG_103/x86_64-centos7-gcc12-opt/setup.sh  # Run2 UL (CentOS7)
#source /cvmfs/sft.cern.ch/lcg/views/LCG_105/x86_64-el9-gcc12-opt/setup.sh      # Run3 early (EL9)
source /cvmfs/sft.cern.ch/lcg/views/LCG_108/x86_64-el9-gcc15-opt/setup.sh       # Run3 current (EL9)

n_total=0
n_ok=0
n_skip=0
n_fail=0

while IFS=$'\t' read -r year ch infile outpath outfile logdir || [ -n "${year}" ]; do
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

    echo "python scripts/skimonefile.py -Y $year -C $ch -I $infile -O ${outroot} 2>&1 | tee ${logfile}"
    python scripts/skimonefile.py -Y "$year" -C "$ch" -I "$infile" -O "${outroot}" < /dev/null 2>&1 | tee "${logfile}"
    rc=${PIPESTATUS[0]}

    if [ "${rc}" -ne 0 ]; then
        rm -f "${outroot}"
        alt_infile=""
        case "${infile}" in
            root://xrootd-cms.infn.it/*)
                alt_infile="root://cmsxrootd.fnal.gov/${infile#root://xrootd-cms.infn.it/}"
                ;;
            root://cmsxrootd.fnal.gov/*)
                alt_infile="root://xrootd-cms.infn.it/${infile#root://cmsxrootd.fnal.gov/}"
                ;;
        esac

        if [ -n "${alt_infile}" ] && { grep -qE "GetBasket|TNetXNGFile|Xrd|ReadBuffer|Cannot open|Failed to open" "${logfile}" || ! grep -q "\[ERROR\]" "${logfile}"; }; then
            echo "[INFO] Retrying skim (attempt 2/2) with fallback redirector: ${alt_infile}" > "${logfile}"
            python scripts/skimonefile.py -Y "$year" -C "$ch" -I "$alt_infile" -O "${outroot}" < /dev/null 2>&1 | tee -a "${logfile}"
            rc=${PIPESTATUS[0]}
            if [ "${rc}" -ne 0 ]; then
                rm -f "${outroot}"
            fi
        fi
    fi

    if [ "${rc}" -eq 0 ] && [ -s "${outroot}" ]; then
        n_ok=$((n_ok + 1))
    else
        echo "[FAIL] Skim failed (rc=${rc}): ${outroot}"
        n_fail=$((n_fail + 1))
    fi
done < "${chunk_tsv}"

echo "[SUMMARY] total=${n_total} ok=${n_ok} skipped=${n_skip} failed=${n_fail}"
if [ "${n_fail}" -ne 0 ]; then
    exit 1
fi
exit 0
