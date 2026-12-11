#!/usr/bin/env python3
"""
Calculate Run 3 Tau Fake Factors (nominal scale factor, stat, and closure syst)
per decay mode from plotIt plots.root files across ABCD regions (lss, los, tss, tos).

When -Y/--years is omitted, evaluates all 5 Run 3 eras individually and also
produces the pooled Run 3 result, printing a tau_fake_factors_run3.json snippet
to stdout at the end.
"""

import argparse
import ctypes
import json
import math
import os
import sys

ALL_ERAS = ['2022', '2022EE', '2023', '2023BPix', '2024']
REGIONS = ('los', 'lss', 'tos', 'tss')

ERA_TO_JSON_KEY = {
    '2022': '2022_preEE',
    '2022EE': '2022_postEE',
    '2023': '2023_preBPix',
    '2023BPix': '2023_postBPix',
    '2024': '2024',
    'Run3': 'Run3',
}

DM_SPECS = [
    ('dm0',  'DM 0 (1-prong)',       1, 1),
    ('dm1',  'DM 1 (1-prong+pi0)',   2, 2),
    ('dm10', 'DM 10 (3-prong)',     11, 11),
    ('dm11', 'DM 11 (3-prong+pi0)', 12, 12),
]

HIST_NAME = 'h_tau1_decayMode_S3'
HIST_GEN_NAME = 'h_tau1_decayMode_gen_S3'


def fail(msg, code=1):
    """Print [ERROR] detectable by checkerror.py and exit."""
    print(f"[ERROR] {msg}")
    sys.exit(code)


def resolve_region_plot_file(version, region, channel, year, postfix=''):
    """Resolve plots.root for a given fake region, channel, and era."""
    base = version.rstrip('/')
    candidates = []
    if base.endswith('_fake'):
        candidates.append(os.path.join(f'{base}_{region}', channel, f'figure_{year}{postfix}', 'plots.root'))
    else:
        candidates.append(os.path.join(f'{base}_fake_{region}', channel, f'figure_{year}{postfix}', 'plots.root'))
        candidates.append(os.path.join(f'{base}_{region}', channel, f'figure_{year}{postfix}', 'plots.root'))

    for path in candidates:
        if os.path.isfile(path):
            return path

    fail(
        f"Missing plots.root for region='{region}', channel='{channel}', era='{year}'. "
        f"Searched: {', '.join(candidates)}"
    )


def _extract_yields_from_canvas(TFile_cls, plot_file_path, hist_all_name, hist_gen_name, bin_lo, bin_hi):
    """Extract (gen_val, gen_var, all_val, all_var, data_val) from plots.root for [bin_lo, bin_hi]."""
    tf = TFile_cls.Open(plot_file_path, 'READ')
    if not tf or tf.IsZombie():
        fail(f"Failed to open ROOT file: '{plot_file_path}'")

    try:
        c_gen = tf.Get(hist_gen_name)
        if not c_gen:
            fail(f"Canvas '{hist_gen_name}' not found in '{plot_file_path}'")
        p_gen = c_gen.GetPrimitive('pad_hi')
        if not p_gen:
            fail(f"Primitive 'pad_hi' missing in '{hist_gen_name}' of '{plot_file_path}'")
        s_gen = p_gen.GetPrimitive('mc_stack_0')
        if not s_gen or not s_gen.GetStack() or not s_gen.GetStack().Last():
            fail(f"MC stack 'mc_stack_0' missing/empty in '{hist_gen_name}' of '{plot_file_path}'")
        h_gen = s_gen.GetStack().Last()
        gen_err = ctypes.c_double(0.0)
        gen_int = float(h_gen.IntegralAndError(bin_lo, bin_hi, gen_err))

        c_all = tf.Get(hist_all_name)
        if not c_all:
            fail(f"Canvas '{hist_all_name}' not found in '{plot_file_path}'")
        p_all = c_all.GetPrimitive('pad_hi')
        if not p_all:
            fail(f"Primitive 'pad_hi' missing in '{hist_all_name}' of '{plot_file_path}'")
        s_all = p_all.GetPrimitive('mc_stack_0')
        if not s_all or not s_all.GetStack() or not s_all.GetStack().Last():
            fail(f"MC stack 'mc_stack_0' missing/empty in '{hist_all_name}' of '{plot_file_path}'")
        h_all = s_all.GetStack().Last()
        all_err = ctypes.c_double(0.0)
        all_int = float(h_all.IntegralAndError(bin_lo, bin_hi, all_err))

        data_int = None
        for prim in p_all.GetListOfPrimitives():
            if prim.InheritsFrom('TH1'):
                data_int = float(prim.Integral(bin_lo, bin_hi))
                break
        if data_int is None:
            fail(f"Data TH1 primitive missing in '{hist_all_name}' of '{plot_file_path}'")

        return gen_int, float(gen_err.value) ** 2, all_int, float(all_err.value) ** 2, int(round(data_int))
    finally:
        tf.Close()


def compute_dm_ff(region_totals, label=''):
    """
    Compute Fake Factor, SF, stat uncertainty, and Option-B closure syst
    from summed ABCD yields across one or more eras.

    Each region entry in region_totals is a dict with keys:
      'gen': float, 'gen_var': float, 'all': float, 'all_var': float, 'data': int/float
    Uses:
      - Exact disjoint subset variance for MC fakes: Var(all - gen) = Var(all) - Var(gen).
      - Exact Poisson uncertainty for Data subtraction: Var(data - gen) = N_data + Var(gen).
      - Option B closure systematic: syst_frac = max(|closure_diff|, sigma_closure_diff).
    """
    nsub = {}
    for reg in REGIONS:
        r = region_totals[reg]
        gen = float(r['gen'])
        gen_var = float(r['gen_var'])
        all_mc = float(r['all'])
        all_var = float(r['all_var'])
        ndata = float(r['data'])

        fake_var = all_var - gen_var
        if fake_var < -1e-6 * max(abs(all_var), 1.0):
            fail(f"{label} region '{reg}': negative MC fake variance (all_var={all_var}, gen_var={gen_var}).")
        fake_var = max(0.0, fake_var)

        nsub_mc = all_mc - gen
        d_nsub_mc = math.sqrt(fake_var)

        if ndata < 0.0:
            fail(f"{label} region '{reg}': negative data count ({ndata}).")
        data_var = ndata  # Poisson variance N_data
        nsub_data = ndata - gen
        d_nsub_data = math.sqrt(data_var + max(0.0, gen_var))

        nsub[reg] = {
            'gen': gen, 'd_gen': math.sqrt(max(0.0, gen_var)),
            'mc_total': all_mc, 'd_mc_total': math.sqrt(max(0.0, all_var)),
            'ndata': ndata,
            'mc_fake': nsub_mc, 'd_mc_fake': d_nsub_mc,
            'data_fake': nsub_data, 'd_data_fake': d_nsub_data,
        }

    # Check non-zero denominators required for ABCD ratios
    for name, val in [
        ('lss data_fake', nsub['lss']['data_fake']),
        ('los data_fake', nsub['los']['data_fake']),
        ('tss data_fake', nsub['tss']['data_fake']),
        ('tos mc_fake', nsub['tos']['mc_fake']),
        ('lss mc_fake', nsub['lss']['mc_fake']),
        ('los mc_fake', nsub['los']['mc_fake']),
        ('tss mc_fake', nsub['tss']['mc_fake']),
    ]:
        if val == 0.0:
            fail(f"{label}: zero yield in '{name}', cannot divide.")

    lss_d, d_lss_d = nsub['lss']['data_fake'], nsub['lss']['d_data_fake']
    tss_d, d_tss_d = nsub['tss']['data_fake'], nsub['tss']['d_data_fake']
    los_d, d_los_d = nsub['los']['data_fake'], nsub['los']['d_data_fake']
    tos_m, d_tos_m = nsub['tos']['mc_fake'],   nsub['tos']['d_mc_fake']

    # Data Fake Factor FF = TSS_data / LSS_data
    ff = tss_d / lss_d
    rel_ff = math.hypot(d_tss_d / tss_d, d_lss_d / lss_d)
    d_ff = abs(ff) * rel_ff

    # Predicted fake yield in TOS from data: los_data * FF
    fake_nevent = los_d * ff
    rel_fake_nevent = math.hypot(d_los_d / los_d, rel_ff)
    d_fake_nevent = abs(fake_nevent) * rel_fake_nevent

    # Scale factor SF = fake_nevent / tos_mc_fake
    sf = fake_nevent / tos_m
    stat_frac = math.hypot(rel_fake_nevent, d_tos_m / tos_m)
    d_sf = abs(sf) * stat_frac

    # Recalculated Data/MC in TOS (fake_nevent and gen_tos are disjoint in event space)
    new_mc = nsub['tos']['gen'] + fake_nevent
    d_new_mc = math.hypot(nsub['tos']['d_gen'], d_fake_nevent)

    # MC Closure: fake_closure = los_mc * (tss_mc / lss_mc), diff = 1 - fake_closure / tos_mc
    lss_m, d_lss_m = nsub['lss']['mc_fake'], nsub['lss']['d_mc_fake']
    tss_m, d_tss_m = nsub['tss']['mc_fake'], nsub['tss']['d_mc_fake']
    los_m, d_los_m = nsub['los']['mc_fake'], nsub['los']['d_mc_fake']

    fake_closure = los_m * (tss_m / lss_m)
    rel_closure = math.sqrt((d_los_m / los_m) ** 2 + (d_tss_m / tss_m) ** 2 + (d_lss_m / lss_m) ** 2)
    d_fake_closure = abs(fake_closure) * rel_closure

    ratio_closure = fake_closure / tos_m
    closure_diff = 1.0 - ratio_closure
    closure_diff_err = abs(ratio_closure) * math.hypot(rel_closure, d_tos_m / tos_m)

    # Option B conservative systematic: max(|central non-closure|, statistical precision of closure test)
    syst_frac = max(abs(closure_diff), closure_diff_err)

    return {
        'nsub': nsub,
        'ff': ff, 'd_ff': d_ff,
        'fake_nevent': fake_nevent, 'd_fake_nevent': d_fake_nevent,
        'sf': sf, 'd_sf': d_sf, 'stat_frac': stat_frac,
        'new_mc': new_mc, 'd_new_mc': d_new_mc,
        'fake_closure': fake_closure, 'd_fake_closure': d_fake_closure,
        'closure_diff': closure_diff, 'closure_diff_err': closure_diff_err,
        'syst_frac': syst_frac,
    }


def _round_sig(val, sig=4):
    """Round float to `sig` significant digits for clean JSON serialization."""
    if val == 0.0:
        return 0.0
    return float(f"{val:.{sig}g}")


def _print_dm_report(era_label, dm_title, res):
    """Print human-readable ABCD breakdown and FF/SF summary for one (era, DM)."""
    nsub = res['nsub']
    print(f"\n================ [{era_label}] {dm_title} ================")
    for reg in ('los', 'lss', 'tos', 'tss'):
        r = nsub[reg]
        print(
            f"[{reg.upper()}] Data: {int(r['ndata']):<7d} | "
            f"MC Total: {r['mc_total']:.2f} +/- {r['d_mc_total']:.2f} | "
            f"Gen(1..5): {r['gen']:.2f} +/- {r['d_gen']:.2f} | "
            f"DataFake: {r['data_fake']:.2f} +/- {r['d_data_fake']:.2f} | "
            f"MCFake: {r['mc_fake']:.2f} +/- {r['d_mc_fake']:.2f}"
        )

    sf = res['sf']
    stat_f = res['stat_frac']
    syst_f = res['syst_frac']
    tos_d = nsub['tos']['ndata']
    tos_m = nsub['tos']['mc_total']
    new_m = res['new_mc']
    ff_rel = abs(res['d_ff'] / res['ff']) * 100.0 if res['ff'] != 0.0 else 0.0

    print(f"FF = TSS_data/LSS_data = {res['ff']:.5f} +/- {res['d_ff']:.5f} ({ff_rel:.2f}%)")
    print(f"Fake event in TOS = {res['fake_nevent']:.2f} +/- {res['d_fake_nevent']:.2f}")
    print(f"SF = Fake_TOS / MC_fake_TOS = {sf:.4f} +/- {res['d_sf']:.4f} (rel stat: {100.0 * stat_f:.2f}%)")
    print(f"  stat frac = {stat_f:.4g}, statup = {sf * (1.0 + stat_f):.4g}, statdown = {sf * (1.0 - stat_f):.4g}")
    if tos_m > 0.0 and new_m > 0.0:
        print(f"Recalculated TOS MC = {new_m:.2f} +/- {res['d_new_mc']:.2f} | Data/MC: {tos_d / tos_m:.3f} -> {tos_d / new_m:.3f}")
    print(f"MC closure pred = {res['fake_closure']:.2f} +/- {res['d_fake_closure']:.2f}")
    print(f"Closure diff = {100.0 * res['closure_diff']:+.2f} +/- {100.0 * res['closure_diff_err']:.2f}%")
    print(f"  syst frac (Option B max(|diff|, sigma_diff)) = {syst_f:.4g}, systup = {sf * (1.0 + syst_f):.4g}, systdown = {sf * (1.0 - syst_f):.4g}")


def build_json_payload(channel, results_by_era):
    """Build tau_fake_factors_run3.json-compatible dict for one channel."""
    ch_key = f'{channel}_ch'
    payload = {ch_key: {}}
    for dm_key, _, _, _ in DM_SPECS:
        payload[ch_key][dm_key] = {}
        for era_key, dm_map in results_by_era.items():
            json_era = ERA_TO_JSON_KEY.get(era_key, era_key)
            r = dm_map[dm_key]
            payload[ch_key][dm_key][json_era] = {
                'nom': _round_sig(r['sf']),
                'stat': _round_sig(r['stat_frac']),
                'syst': _round_sig(r['syst_frac']),
            }
    return payload


def parse_args(argv=None):
    parser = argparse.ArgumentParser(
        description='Calculate per-era and Run 3 combined Tau Fake Factors from ROOT files.'
    )
    parser.add_argument('-V', '--version', required=True, type=str,
                        help='Input folder prefix (e.g. process_1111_v1 or process_1111_v1_fake)')
    parser.add_argument('-C', '--channel', required=True, choices=['muon', 'electron'],
                        help='Analysis channel')
    parser.add_argument('-Y', '--years', nargs='+', default=None,
                        help='Optional list of eras. Omit to run all 5 Run 3 eras + combined Run 3.')
    parser.add_argument('--postfix', default='',
                        help='Optional postfix appended to figure_<year><postfix>')
    return parser.parse_args(argv)


def main(argv=None):
    args = parse_args(argv)

    try:
        from ROOT import TFile
    except ImportError as exc:
        fail(f"PyROOT is required to read plots.root files: {exc}")

    if args.years is None:
        era_list = list(ALL_ERAS)
        include_combined = True
        combined_key = 'Run3'
    else:
        era_list = list(args.years)
        include_combined = len(era_list) > 1
        combined_key = 'Run3' if set(era_list) == set(ALL_ERAS) else '+'.join(era_list)

    # Collect per-era raw integrals for each DM
    raw_by_era = {yr: {} for yr in era_list}
    for yr in era_list:
        for dm_key, _, bin_lo, bin_hi in DM_SPECS:
            raw_by_era[yr][dm_key] = {}
            for reg in REGIONS:
                plot_file_path = resolve_region_plot_file(args.version, reg, args.channel, yr, args.postfix)
                gen_i, gen_v, all_i, all_v, ndata = _extract_yields_from_canvas(
                    TFile, plot_file_path, HIST_NAME, HIST_GEN_NAME, bin_lo, bin_hi
                )
                raw_by_era[yr][dm_key][reg] = {
                    'gen': gen_i, 'gen_var': gen_v,
                    'all': all_i, 'all_var': all_v,
                    'data': ndata,
                }

    results_by_era = {}
    for yr in era_list:
        results_by_era[yr] = {}
        for dm_key, dm_title, _, _ in DM_SPECS:
            res = compute_dm_ff(raw_by_era[yr][dm_key], label=f'{args.channel}/{yr}/{dm_key}')
            results_by_era[yr][dm_key] = res
            _print_dm_report(yr, dm_title, res)

    if include_combined:
        results_by_era[combined_key] = {}
        for dm_key, dm_title, _, _ in DM_SPECS:
            summed = {}
            for reg in REGIONS:
                summed[reg] = {
                    'gen':     sum(raw_by_era[yr][dm_key][reg]['gen']     for yr in era_list),
                    'gen_var': sum(raw_by_era[yr][dm_key][reg]['gen_var'] for yr in era_list),
                    'all':     sum(raw_by_era[yr][dm_key][reg]['all']     for yr in era_list),
                    'all_var': sum(raw_by_era[yr][dm_key][reg]['all_var'] for yr in era_list),
                    'data':    sum(raw_by_era[yr][dm_key][reg]['data']    for yr in era_list),
                }
            res = compute_dm_ff(summed, label=f'{args.channel}/{combined_key}/{dm_key}')
            results_by_era[combined_key][dm_key] = res
            _print_dm_report(combined_key, dm_title, res)

    payload = build_json_payload(args.channel, results_by_era)
    print("\n=== JSON Output (tau_fake_factors_run3.json format) ===")
    print(json.dumps(payload, indent=2))


if __name__ == '__main__':
    main()
