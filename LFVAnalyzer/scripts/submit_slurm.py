#!/usr/bin/env python3
"""Unified Slurm chunked & queue-throttled submission manager for Run 3 Skim and Process."""

import argparse
import getpass
import math
import os
import re
import subprocess
import sys
import time
from datetime import datetime

ALL_YEARS = ["v12_2022", "v12_2022EE", "v12_2023", "v12_2023BPix", "v15_2024"]
ALL_CHANNELS = ["muon", "electron"]


def ts():
    return datetime.now().strftime("%Y-%m-%d %H:%M:%S")


def sanitize_token(text, maxlen=48):
    cleaned = re.sub(r"[^A-Za-z0-9._-]+", "_", text).strip("_")
    return cleaned[:maxlen] if cleaned else "item"


def expand_years(years_arg):
    out = []
    for y in years_arg:
        items = ALL_YEARS if y.lower() == "all" else [y]
        for item in items:
            if item not in out:
                out.append(item)
    return out


def expand_channels(channels_arg):
    out = []
    for c in channels_arg:
        items = ALL_CHANNELS if c.lower() == "all" else [c]
        for item in items:
            if item not in ALL_CHANNELS:
                raise ValueError(f"Unsupported channel '{item}' (expected muon, electron, or all).")
            if item not in out:
                out.append(item)
    return out


def should_skip_task(outroot, logfile, skip_existing, check_log_error):
    """Return True if output .root is non-empty and passes optional [ERROR] log check."""
    if not skip_existing:
        return False, False
    if not os.path.isfile(outroot) or os.path.getsize(outroot) <= 0:
        return False, False
    if check_log_error and os.path.isfile(logfile):
        try:
            with open(logfile, "r", errors="replace") as lf:
                if "[ERROR]" in lf.read():
                    return False, True
        except OSError:
            return False, True
    return True, False


def build_skim_tasks(args, skim_base, nano_base):
    years = expand_years(args.years)
    channels = expand_channels(args.channels)

    all_tasks = []
    skipped_count = 0
    error_rerun_count = 0

    for year in years:
        ds_dir = os.path.join("data", "dataset", year)
        if not os.path.isdir(ds_dir):
            raise FileNotFoundError(f"Dataset directory not found: {ds_dir}")

        ds_files = sorted(fn for fn in os.listdir(ds_dir) if "dataset_" in fn and "json" not in fn)
        for ch in channels:
            tgdir = os.path.join(skim_base, args.version, ch, "DATAMC", year)
            logbase = os.path.join(skim_base, args.version, ch, "log", year)
            if not args.dry:
                os.makedirs(tgdir.replace("DATAMC", "data"), exist_ok=True)
                os.makedirs(tgdir.replace("DATAMC", "mc"), exist_ok=True)
                os.makedirs(logbase, exist_ok=True)

            for fn in ds_files:
                fname = fn.replace("dataset_", "").replace(".txt", "")
                if "muon" in fname.lower() and "mu" not in ch:
                    continue
                if "egamma" in fname.lower() and "ele" not in ch:
                    continue
                if "QCD" in fname and "Mu" in fname and "mu" not in ch:
                    continue
                if "QCD" in fname and "EM" in fname and "ele" not in ch:
                    continue
                if "MuTau-LFV" in fname and "mu" not in ch:
                    continue
                if "ETau-LFV" in fname and "ele" not in ch:
                    continue
                if args.dataset and not any(i in fname for i in args.dataset):
                    continue
                if args.dataOrMC == "data":
                    if "muon" not in fname.lower() and "egamma" not in fname.lower():
                        continue
                elif args.dataOrMC == "mc":
                    if "muon" in fname.lower() or "egamma" in fname.lower():
                        continue

                txt_path = os.path.join(ds_dir, fn)
                with open(txt_path, "r") as f:
                    for raw_line in f:
                        line = raw_line.strip()
                        if not line or line.startswith("#") or ".root" not in line:
                            continue

                        lsplit = line.split("/")
                        if len(lsplit) < 2:
                            continue
                        dir_num = lsplit[-2]
                        root_name = lsplit[-1]

                        if args.name and (f"{dir_num}_{root_name.replace('.root', '')}" not in args.name):
                            continue

                        is_data_path = any("Run20" in part for part in lsplit)
                        outputdir = os.path.join(
                            tgdir.replace("DATAMC", "data" if is_data_path else "mc"),
                            fname,
                        )
                        logdir = os.path.join(logbase, fname)
                        outfile = f"{dir_num}_{root_name}"
                        outroot = os.path.join(outputdir, outfile)
                        logfile = os.path.join(logdir, outfile[:-4] + "log" if outfile.endswith(".root") else outfile + ".log")

                        skip, was_err = should_skip_task(outroot, logfile, args.skip_existing, args.check_log_error)
                        if skip:
                            skipped_count += 1
                            continue
                        if was_err:
                            error_rerun_count += 1

                        if args.local:
                            nano_ver = year.split("_")[0] if "_" in year else "v12"
                            if "data" in line and "/store/data/" in line:
                                infile = os.path.join(nano_base, "data", nano_ver, line.split("/store/data/", 1)[1])
                            elif "mc" in line and "/store/mc/" in line:
                                infile = os.path.join(nano_base, "mc", nano_ver, line.split("/store/mc/", 1)[1])
                            else:
                                infile = line
                        elif args.path == "fnal":
                            infile = "root://cmsxrootd.fnal.gov/" + line
                        else:
                            prefix = args.path if args.path.endswith("/") else args.path + "/"
                            infile = prefix + line.lstrip("/")

                        all_tasks.append({
                            "group_key": (year, ch, fname),
                            "job_tag": f"{year}_{ch}_{fname}",
                            "fields": [year, ch, infile, outputdir, outfile, logdir],
                            "forced_rerun": was_err,
                        })

    return all_tasks, skipped_count, error_rerun_count


def build_process_syst_list(year, ch, syst_opt):
    if syst_opt == "nosyst":
        return [""]

    jes_year = re.sub(r"^v\d+_", "", year)
    syst_list = [
        "", "__tesup", "__tesdown", "__jerup", "__jerdown",
        "__jesAbsoluteup", "__jesAbsolutedown",
        f"__jesAbsolute_{jes_year}up", f"__jesAbsolute_{jes_year}down",
        "__jesBBEC1up", "__jesBBEC1down",
        f"__jesBBEC1_{jes_year}up", f"__jesBBEC1_{jes_year}down",
        "__jesEC2up", "__jesEC2down",
        f"__jesEC2_{jes_year}up", f"__jesEC2_{jes_year}down",
        "__jesHFup", "__jesHFdown",
        f"__jesHF_{jes_year}up", f"__jesHF_{jes_year}down",
        "__jesRelativeBalup", "__jesRelativeBaldown",
        f"__jesRelativeSample_{jes_year}up", f"__jesRelativeSample_{jes_year}down",
        "__jesFlavorPureGluonup", "__jesFlavorPureGluondown",
        "__jesFlavorPureQuarkup", "__jesFlavorPureQuarkdown",
        "__jesFlavorPureCharmup", "__jesFlavorPureCharmdown",
        "__jesFlavorPureBottomup", "__jesFlavorPureBottomdown",
        "__metUnclustup", "__metUnclustdown",
    ]
    if ch == "muon":
        syst_list.extend(["__muonscaleup", "__muonscaledown", "__muonsmearup", "__muonsmeardown"])
    elif ch == "electron":
        syst_list.extend(["__elescaleup", "__elescaledown", "__elesmearup", "__elesmeardown"])
    return syst_list


def build_process_tasks(args, skim_base, workdir):
    years = expand_years(args.years)
    channels = expand_channels(args.channels)
    modes = args.modes if args.modes else [""]

    if args.ff and any(m != "" for m in modes):
        raise ValueError("Cannot combine --ff with -M/--modes.")
    if len(modes) > 1 and "{mode}" not in args.outdir:
        raise ValueError("Multiple -M/--modes require '{mode}' placeholder in -O/--outdir (e.g. process_v1_fake_{mode}).")

    syst_ext = ["__tuneup", "__tunedown", "__hdampup", "__hdampdown"]
    split_patterns = set(args.split_datasets or [])

    all_tasks = []
    skipped_count = 0
    error_rerun_count = 0

    for mode in modes:
        outdir_name = args.outdir.format(mode=mode) if "{mode}" in args.outdir else args.outdir
        mode_flag = "--ff" if args.ff else (mode if mode else "NONE")

        for year in years:
            for ch in channels:
                indir = os.path.join(skim_base, args.version, ch)
                tgdir = os.path.join(workdir, outdir_name, ch, year)
                logdir = os.path.join(tgdir, "log")

                datadir = os.path.join(indir, "data", year)
                mcdir = os.path.join(indir, "mc", year)
                if not os.path.isdir(datadir) and not os.path.isdir(mcdir):
                    raise FileNotFoundError(f"Skim input directories not found: {datadir} / {mcdir}")

                data_list = sorted(
                    os.path.join(datadir, s) for s in os.listdir(datadir)
                    if os.path.isdir(os.path.join(datadir, s))
                ) if os.path.isdir(datadir) else []
                mc_list = sorted(
                    os.path.join(mcdir, s) for s in os.listdir(mcdir)
                    if os.path.isdir(os.path.join(mcdir, s))
                ) if os.path.isdir(mcdir) else []

                if not args.dry:
                    os.makedirs(tgdir, exist_ok=True)
                    os.makedirs(logdir, exist_ok=True)

                syst_list = build_process_syst_list(year, ch, args.syst)
                dataset_list = [(ds, True) for ds in data_list] + [(ds, False) for ds in mc_list]

                for ds, is_data in dataset_list:
                    if len(mode) > 0 and "Tau-LFV-" in ds:
                        continue
                    if "fakeTau" in outdir_name and any(n in ds for n in ["Tau-LFV-", "SingleMuon", "QCD_"]):
                        continue
                    elif "genuineTau" in outdir_name and "QCD_" in ds:
                        continue
                    if args.dataset and not any(i in ds for i in args.dataset):
                        continue
                    if args.dataOrMC == "data" and not is_data:
                        continue
                    if args.dataOrMC == "mc" and is_data:
                        continue

                    to_split = args.split or any(pat in ds for pat in split_patterns)
                    rootfiles = []
                    if to_split:
                        rootfiles = sorted(
                            os.path.join(ds, fn) for fn in os.listdir(ds)
                            if fn.endswith(".root") and os.path.isfile(os.path.join(ds, fn))
                        )

                    dataset_name = os.path.basename(ds)
                    is_ext_syst = any(tag in dataset_name for tag in syst_ext)

                    for src in syst_list:
                        outfname = f"hist_{dataset_name}{src}.root"
                        if is_data:
                            if src != "":
                                continue
                            syst_arg = "data"
                            use_split = to_split
                        elif src == "" and not is_ext_syst:
                            if args.syst == "all":
                                syst_arg = "all"
                                use_split = to_split
                            elif args.syst == "theory":
                                syst_arg = "theory" if any(k in dataset_name for k in ["TTto", "ST_t", "Tau-LFV"]) else "all"
                                use_split = to_split and syst_arg == "theory"
                            elif args.syst == "nosyst":
                                syst_arg = "nosyst"
                                use_split = to_split
                            else:
                                syst_arg = args.syst
                                use_split = to_split
                        elif src == "" and is_ext_syst:
                            syst_arg = "nosyst"
                            use_split = to_split
                        else:
                            if is_ext_syst:
                                continue
                            syst_arg = src[2:]
                            use_split = False

                        if use_split:
                            split_dir = os.path.join(tgdir, "split")
                            if not args.dry:
                                os.makedirs(split_dir, exist_ok=True)
                            for fidx, rootf in enumerate(rootfiles):
                                split_out = outfname.replace(".root", f"_{fidx}.root")
                                outroot = os.path.join(split_dir, split_out)
                                logfile = os.path.join(logdir, split_out[:-4] + "log")
                                skip, was_err = should_skip_task(outroot, logfile, args.skip_existing, args.check_log_error)
                                if skip:
                                    skipped_count += 1
                                    continue
                                if was_err:
                                    error_rerun_count += 1
                                all_tasks.append({
                                    "group_key": (outdir_name, year, ch),
                                    "job_tag": f"{year}_{ch}_{dataset_name}_{fidx}",
                                    "fields": [year, ch, rootf, split_dir, split_out, logdir, syst_arg, mode_flag],
                                    "forced_rerun": was_err,
                                })
                        else:
                            outroot = os.path.join(tgdir, outfname)
                            logfile = os.path.join(logdir, outfname[:-4] + "log")
                            skip, was_err = should_skip_task(outroot, logfile, args.skip_existing, args.check_log_error)
                            if skip:
                                skipped_count += 1
                                continue
                            if was_err:
                                error_rerun_count += 1
                            tag_syst = syst_arg if src != "" else "nom"
                            all_tasks.append({
                                "group_key": (outdir_name, year, ch),
                                "job_tag": f"{year}_{ch}_{dataset_name}_{tag_syst}",
                                "fields": [year, ch, ds, tgdir, outfname, logdir, syst_arg, mode_flag],
                                "forced_rerun": was_err,
                            })

    return all_tasks, skipped_count, error_rerun_count


def chunk_tasks(tasks, chunk_size):
    """Group tasks into chunks without mixing distinct group_key boundaries."""
    chunks = []
    cur_group = None
    cur_items = []
    for task in tasks:
        if cur_group != task["group_key"] or len(cur_items) >= chunk_size:
            if cur_items:
                chunks.append(cur_items)
            cur_group = task["group_key"]
            cur_items = [task]
        else:
            cur_items.append(task)
    if cur_items:
        chunks.append(cur_items)
    return chunks


def write_chunk_manifests(chunks, manifest_dir, prefix):
    os.makedirs(manifest_dir, exist_ok=True)
    written = []
    for idx, items in enumerate(chunks):
        tag = sanitize_token(items[0]["job_tag"])
        tsv_path = os.path.abspath(os.path.join(manifest_dir, f"{prefix}_chunk_{idx:05d}_{tag}.tsv"))
        with open(tsv_path, "w") as tf:
            for item in items:
                tf.write("\t".join(item["fields"]) + "\n")
        written.append({
            "tsv_path": tsv_path,
            "job_tag": tag,
            "n_tasks": len(items),
            "forced_rerun": any(item["forced_rerun"] for item in items),
        })
    return written


def get_active_jobs(user=None):
    cmd = ["squeue", "-h", "-r", "-o", "%i"]
    if user:
        cmd[1:1] = ["-u", user]
    for attempt in range(5):
        res = subprocess.run(
            cmd,
            capture_output=True,
            text=True,
        )
        if res.returncode == 0:
            lines = [ln.strip() for ln in res.stdout.splitlines() if ln.strip()]
            return len(lines)
        print(f"[{ts()}] [WARN] squeue failed (attempt {attempt + 1}/5): {res.stderr.strip()}")
        time.sleep(min(5 * (attempt + 1), 30))
    raise RuntimeError("Failed to query squeue after 5 attempts.")


def check_voms_proxy(min_proxy_sec, poll_interval):
    proxy_file = os.environ.get("X509_USER_PROXY", os.path.expanduser("~/proxy/x509up"))
    env = os.environ.copy()
    env["X509_USER_PROXY"] = proxy_file
    while True:
        try:
            res = subprocess.run(
                ["voms-proxy-info", "-file", proxy_file, "-timeleft"],
                capture_output=True,
                text=True,
                env=env,
            )
        except FileNotFoundError:
            try:
                res = subprocess.run(
                    ["/opt/ohpc/pub/voms/voms-proxy-info", "-file", proxy_file, "-timeleft"],
                    capture_output=True,
                    text=True,
                    env=env,
                )
            except FileNotFoundError:
                print(f"[{ts()}] [WARN] voms-proxy-info binary not found; disabling proxy checks.")
                return False

        timeleft = 0
        if res.returncode == 0:
            try:
                timeleft = int(res.stdout.strip().splitlines()[-1])
            except (ValueError, IndexError):
                timeleft = 0
        if timeleft >= min_proxy_sec:
            return True
        print(
            f"[{ts()}] [PAUSE] VOMS proxy timeleft={timeleft}s (< {min_proxy_sec}s) at {proxy_file}. "
            f"Run voms-proxy-init in another shell; rechecking in {poll_interval}s..."
        )
        time.sleep(poll_interval)


def is_transient_slurm_error(stderr_text):
    msg = stderr_text.lower()
    transient_markers = (
        "maxsubmit",
        "qosmax",
        "job limit",
        "job count",
        "maxjobcount",
        "maximum job",
        "too many jobs",
        "socket timed out",
        "unable to contact",
        "temporarily unavailable",
        "try again",
        "slurm_errno",
    )
    return any(tok in msg for tok in transient_markers)


def build_sbatch_base_cmd(args, worker_script, job_name):
    cmd = ["sbatch", "-J", job_name]
    if args.partition:
        cmd.extend(["-p", args.partition])
    if args.time:
        cmd.extend(["--time", args.time])
    if args.mem:
        cmd.extend(["--mem", args.mem])
    if args.cpus_per_task:
        cmd.extend(["--cpus-per-task", str(args.cpus_per_task)])
    if args.extra_sbatch:
        cmd.extend(args.extra_sbatch)
    return cmd


def submit_chunks_throttled(chunks_meta, args, worker_script, workdir, manifest_dir, prefix):
    user = getpass.getuser()
    total = len(chunks_meta)
    submitted = 0
    batch_idx = 0
    is_skim = (args.command == "skim")

    cluster_cap_str = str(args.max_cluster_jobs) if args.max_cluster_jobs > 0 else "off"
    print(f"[{ts()}] Starting submission: {total} chunks (max_jobs={args.max_jobs}, max_cluster_jobs={cluster_cap_str}, batch_size={args.batch_size}, use_array={args.use_array})")

    while submitted < total:
        if is_skim and not args.local and not args.no_proxy_check:
            if not check_voms_proxy(args.min_proxy_sec, args.poll_interval):
                args.no_proxy_check = True

        active_user = get_active_jobs(user)
        user_avail = args.max_jobs - active_user
        avail = user_avail
        queue_info = f"user={active_user}/{args.max_jobs}"

        if args.max_cluster_jobs > 0:
            active_cluster = get_active_jobs(None)
            cluster_avail = args.max_cluster_jobs - active_cluster
            avail = min(user_avail, cluster_avail)
            queue_info += f", cluster={active_cluster}/{args.max_cluster_jobs}"

        if avail <= 0:
            print(f"[{ts()}] Queue full ({queue_info}); waiting {args.poll_interval}s... ({submitted}/{total} chunks submitted)")
            time.sleep(args.poll_interval)
            continue

        n_to_submit = min(avail, args.batch_size, total - submitted)
        slice_chunks = chunks_meta[submitted : submitted + n_to_submit]

        if args.use_array:
            # Skip mixed skip_existing states cleanly by splitting homogeneous runs if needed,
            # or force skip=0 when any chunk in the array has forced error reruns.
            skip_flag = "0" if (not args.skip_existing or any(c["forced_rerun"] for c in slice_chunks)) else "1"
            list_path = os.path.abspath(os.path.join(manifest_dir, f"{prefix}_array_batch_{batch_idx:04d}.list"))
            with open(list_path, "w") as lf:
                for ch_meta in slice_chunks:
                    lf.write(ch_meta["tsv_path"] + "\n")

            array_spec = f"0-{n_to_submit - 1}"
            if args.array_max_concurrent > 0:
                array_spec += f"%{args.array_max_concurrent}"

            cmd = build_sbatch_base_cmd(args, worker_script, f"LFV_{prefix}_{batch_idx:04d}")
            cmd.extend([f"--array={array_spec}", worker_script, list_path, workdir, skip_flag])

            while True:
                res = subprocess.run(cmd, capture_output=True, text=True)
                if res.returncode == 0:
                    submitted += n_to_submit
                    batch_idx += 1
                    print(f"[{ts()}] Submitted array {submitted}/{total} (+{n_to_submit}, {queue_info}): {res.stdout.strip()}")
                    break
                if is_transient_slurm_error(res.stderr + "\n" + res.stdout):
                    print(f"[{ts()}] [THROTTLE] sbatch array deferred ({res.stderr.strip()}); waiting {args.poll_interval}s...")
                    time.sleep(args.poll_interval)
                    continue
                raise RuntimeError(f"Fatal sbatch failure: {' '.join(cmd)}\nstdout: {res.stdout}\nstderr: {res.stderr}")
        else:
            batch_ok = 0
            for offset, ch_meta in enumerate(slice_chunks):
                skip_flag = "0" if (not args.skip_existing or ch_meta["forced_rerun"]) else "1"
                cmd = build_sbatch_base_cmd(args, worker_script, ch_meta["job_tag"][:64])
                cmd.extend([worker_script, ch_meta["tsv_path"], workdir, skip_flag])
                while True:
                    res = subprocess.run(cmd, capture_output=True, text=True)
                    if res.returncode == 0:
                        submitted += 1
                        batch_ok += 1
                        if args.submit_delay > 0:
                            time.sleep(args.submit_delay)
                        break
                    if is_transient_slurm_error(res.stderr + "\n" + res.stdout):
                        print(f"[{ts()}] [THROTTLE] sbatch deferred at {submitted}/{total} ({res.stderr.strip()}); waiting {args.poll_interval}s...")
                        time.sleep(args.poll_interval)
                        continue
                    raise RuntimeError(f"Fatal sbatch failure: {' '.join(cmd)}\nstdout: {res.stdout}\nstderr: {res.stderr}")
            print(f"[{ts()}] Submitted batch {submitted}/{total} (+{batch_ok}, {queue_info})")


def make_common_parser():
    p = argparse.ArgumentParser(add_help=False)
    p.add_argument("--max-jobs", type=int, default=800, help="Maximum total queued+running jobs for $USER (default: 800)")
    p.add_argument("--max-cluster-jobs", type=int, default=7500, help="Maximum total cluster-wide queued+running jobs before pausing; 0 disables (default: 7500)")
    p.add_argument("--batch-size", type=int, default=100, help="Jobs submitted per polling cycle (default: 100)")
    p.add_argument("--poll-interval", type=int, default=60, help="Seconds to sleep when queue is full (default: 60)")
    p.add_argument("--submit-delay", type=float, default=0.05, help="Seconds between individual sbatch calls (default: 0.05)")
    p.add_argument("--use-array", action="store_true", help="Submit each batch via sbatch --array=0-(N-1)")
    p.add_argument("--array-max-concurrent", type=int, default=0, help="Optional %%K concurrency cap for --use-array (0 = unlimited)")
    p.add_argument("--skip-existing", dest="skip_existing", action="store_true", default=True, help="Skip tasks with existing non-empty .root output (default: True)")
    p.add_argument("--no-skip-existing", dest="skip_existing", action="store_false", help="Resubmit all tasks even if output exists")
    p.add_argument("--check-log-error", action="store_true", help="Resubmit existing outputs if corresponding .log contains '[ERROR]'")
    p.add_argument("--partition", type=str, default="", help="Override Slurm -p partition")
    p.add_argument("--time", type=str, default="", help="Override Slurm --time limit (e.g. 08:00:00)")
    p.add_argument("--mem", type=str, default="", help="Override Slurm --mem (e.g. 2gb)")
    p.add_argument("--cpus-per-task", type=int, default=0, help="Override Slurm --cpus-per-task")
    p.add_argument("--extra-sbatch", nargs="*", default=[], help="Extra raw arguments passed to sbatch")
    p.add_argument("--manifest-dir", type=str, default="", help="Directory for generated chunk TSV manifests")
    p.add_argument("--dry", action="store_true", help="Dry run: report task/chunk counts and sample sbatch command without submitting")
    return p


def parse_args():
    common = make_common_parser()
    parser = argparse.ArgumentParser(
        description="Unified chunked & queue-throttled Slurm submitter for LFVAnalyzer skim & process."
    )
    subparsers = parser.add_subparsers(dest="command", required=True)

    p_skim = subparsers.add_parser("skim", parents=[common], help="Submit chunked skim jobs")
    p_skim.add_argument("-V", "--version", required=True, help="Skim version directory under LFV_SKIM_DIR")
    p_skim.add_argument("-Y", "--years", nargs="+", required=True, help="Era list or 'all' (v12_2022 .. v15_2024)")
    p_skim.add_argument("-C", "--channels", nargs="+", required=True, help="Channels: muon, electron, or 'all'")
    p_skim.add_argument("-D", "--dataset", nargs="+", default=[], help="Dataset substring filter")
    p_skim.add_argument("-N", "--name", type=str, default="", help="Single file substring filter (<dirNum>_<uuid>)")
    p_skim.add_argument("-F", "--dataOrMC", type=str, choices=["", "data", "mc"], default="", help="Process data-only or mc-only")
    p_skim.add_argument("--local", action="store_true", help="Use local LFV_NANO_DIR paths")
    p_skim.add_argument("-P", "--path", type=str, default="root://xrootd-cms.infn.it/", help="XRootD redirector or 'fnal'")
    p_skim.add_argument("--files-per-job", type=int, default=10, help="Input NanoAOD files bundled per Slurm job (default: 10)")
    p_skim.add_argument("--min-proxy-sec", type=int, default=3600, help="Minimum VOMS proxy lifetime (s) before pausing skim submission")
    p_skim.add_argument("--no-proxy-check", action="store_true", help="Disable VOMS proxy lifetime check")

    p_proc = subparsers.add_parser("process", parents=[common], help="Submit chunked/throttled process jobs")
    p_proc.add_argument("-V", "--version", required=True, help="Skim version directory under LFV_SKIM_DIR")
    p_proc.add_argument("-O", "--outdir", required=True, help="Output folder (supports {mode} when using -M)")
    p_proc.add_argument("-Y", "--years", nargs="+", required=True, help="Era list or 'all'")
    p_proc.add_argument("-C", "--channels", nargs="+", required=True, help="Channels: muon, electron, or 'all'")
    p_proc.add_argument("-S", "--syst", type=str, default="theory", help="Systematic mode: theory, all, or nosyst (default: theory)")
    p_proc.add_argument("-M", "--modes", nargs="*", default=[], help="Fake-factor modes, e.g. lss los tss tos")
    p_proc.add_argument("--ff", action="store_true", help="Apply tau fake factors for final selection")
    p_proc.add_argument("-D", "--dataset", nargs="+", default=[], help="Dataset substring filter")
    p_proc.add_argument("-F", "--dataOrMC", type=str, choices=["", "data", "mc"], default="", help="Process data-only or mc-only")
    p_proc.add_argument("--split", action="store_true", help="Split all datasets into per-file nominal jobs")
    p_proc.add_argument("--split-datasets", nargs="*", default=[], help="Split datasets matching these substrings (e.g. TTto2L2Nu TTtoLNu2Q)")
    p_proc.add_argument("--tasks-per-job", type=int, default=1, help="Process tasks bundled per Slurm job (default: 1)")

    return parser.parse_args()


def main():
    args = parse_args()
    workdir = os.getcwd()
    if not os.path.isdir(os.path.join(workdir, "scripts")):
        print("[ERROR] Run submit_slurm.py from LFVAnalyzer root directory (where 'scripts/' exists).", file=sys.stderr)
        sys.exit(1)

    skim_base = os.environ.get("LFV_SKIM_DIR", "/data2/common/skimmed_NanoAOD")
    nano_base = os.environ.get("LFV_NANO_DIR", "/data2/common/NanoAOD")

    if args.command == "skim":
        if args.files_per_job < 1:
            raise ValueError("--files-per-job must be >= 1")
        tasks, skipped, err_reruns = build_skim_tasks(args, skim_base, nano_base)
        chunk_size = args.files_per_job
        worker_script = os.path.join("scripts", "job_slurm_skim_chunk.sh")
        default_manifest = os.path.join(skim_base, args.version, "submit_manifests", f"skim_{datetime.now().strftime('%Y%m%d_%H%M%S')}")
    else:
        if args.tasks_per_job < 1:
            raise ValueError("--tasks-per-job must be >= 1")
        tasks, skipped, err_reruns = build_process_tasks(args, skim_base, workdir)
        chunk_size = args.tasks_per_job
        worker_script = os.path.join("scripts", "job_slurm_process_chunk.sh")
        outdir_token = sanitize_token(args.outdir.replace("{mode}", "modes"))
        default_manifest = os.path.join(workdir, "submit_manifests", f"proc_{outdir_token}_{datetime.now().strftime('%Y%m%d_%H%M%S')}")

    chunks = chunk_tasks(tasks, chunk_size)

    cluster_cap_str = str(args.max_cluster_jobs) if args.max_cluster_jobs > 0 else "off"
    print(f"[{ts()}] Summary ({args.command}):")
    print(f"  - Active tasks to run : {len(tasks)} (error reruns included: {err_reruns})")
    print(f"  - Skipped existing    : {skipped}")
    print(f"  - Chunk size          : {chunk_size}")
    print(f"  - Slurm jobs/chunks   : {len(chunks)} (max_jobs={args.max_jobs}, max_cluster_jobs={cluster_cap_str}, batch={args.batch_size}, est. cycles: {math.ceil(len(chunks) / max(1, args.batch_size))})")

    if not chunks:
        print(f"[{ts()}] Nothing to submit.")
        return

    if args.dry:
        sample = chunks[0]
        skip_flag = "0" if (not args.skip_existing or any(c["forced_rerun"] for c in sample)) else "1"
        manifest_dir = args.manifest_dir or default_manifest
        if args.use_array:
            b = min(args.batch_size, len(chunks))
            arr = f"0-{b - 1}" + (f"%{args.array_max_concurrent}" if args.array_max_concurrent > 0 else "")
            cmd = build_sbatch_base_cmd(args, worker_script, f"LFV_{args.command}_0000") + [
                f"--array={arr}", worker_script, os.path.join(manifest_dir, f"{args.command}_array_batch_0000.list"), workdir, skip_flag
            ]
        else:
            cmd = build_sbatch_base_cmd(args, worker_script, sample[0]["job_tag"][:64]) + [
                worker_script, os.path.join(manifest_dir, f"{args.command}_chunk_00000_{sanitize_token(sample[0]['job_tag'])}.tsv"), workdir, skip_flag
            ]
        print(f"  - Manifest dir        : {manifest_dir}")
        print(f"  - Sample sbatch cmd   : {' '.join(cmd)}")
        print("  - Sample chunk[0] rows:")
        for row in sample[:3]:
            print(f"      {' | '.join(row['fields'])}")
        if len(sample) > 3:
            print(f"      ... (+{len(sample) - 3} more rows in chunk[0])")
        return

    manifest_dir = args.manifest_dir or default_manifest
    chunks_meta = write_chunk_manifests(chunks, manifest_dir, args.command)
    print(f"[{ts()}] Wrote {len(chunks_meta)} chunk manifest(s) to {manifest_dir}")
    submit_chunks_throttled(chunks_meta, args, worker_script, workdir, manifest_dir, args.command)
    print(f"[{ts()}] All {len(chunks_meta)} chunks submitted.")


if __name__ == "__main__":
    main()
