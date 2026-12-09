import os, shutil, re, sys
from subprocess import call
from collections import OrderedDict

import argparse
parser = argparse.ArgumentParser(usage="%prog [options]")
parser.add_argument("-I", "--input", dest="input", type=str, default="", help="Input folder name")
parser.add_argument("-Y", "--year", dest="year", type=str, default="", help="Select 2022, 2022EE, 2023, 2023BPix, or 2024 for years")
parser.add_argument("-C", "--channel", dest="channel", type=str, default="", help="Select muon or electron")
parser.add_argument("-D", dest="DNN", action="store_true", default=False, help="Run for DNN histograms")
parser.add_argument("-F", dest="tauFF", action="store_true", default=False, help="Run for tauFF")
parser.add_argument("--postfix", dest="postfix", type=str, default="", help="Add postfix to output here, to have rebinning for histograms")
options = parser.parse_args()

year = options.year
channel = options.channel

config_path = '../plotIt/configs/Run3_'+channel+'/'
dest_path = os.path.join('./', options.input)
tmp_file_name = 'temp_' + year + '_forSyst.yml'
string_to_add = 'systematics:\n'
plot_to_add = "plots:\n  include: ['histos_yield.yml']\n\n"
if options.tauFF:
    plot_to_add = "plots:\n  include: ['histos_yield_S5.yml']\n\n"
if options.DNN: plot_to_add = "plots:\n  include: ['histos_dnn.yml']\n\n"

if   year.endswith("2022")    : tauYear = "2022_preEE"
elif year.endswith("2022EE")  : tauYear = "2022_postEE"
elif year.endswith("2023")    : tauYear = "2023_preBPix"
elif year.endswith("2023BPix"): tauYear = "2023_postBPix"
elif year.endswith("2024")    : tauYear = "2024"
else                          : tauYear = year

if   year.endswith("2022")    : btag_year = "2022"
elif year.endswith("2022EE")  : btag_year = "2022EE"
elif year.endswith("2023")    : btag_year = "2023"
elif year.endswith("2023BPix"): btag_year = "2023BPix"
elif year.endswith("2024")    : btag_year = "2024"
else                          : btag_year = year

# [JME-03 Option 2] Sub-era specific JES naming (2022, 2022EE, 2023, 2023BPix, 2024)
jes_year = btag_year

if os.path.exists(config_path + tmp_file_name):
    os.remove(config_path + tmp_file_name)
#shutil.copy2(config_path + 'config_' + year + '.yml', config_path + tmp_file_name)

if channel == "muon":
    lep_systs = ['muid_stat', 'muid_syst', 'muiso_stat', 'muiso_syst', 'mutrg_stat', 'mutrg_syst', 'muonscale', 'muonsmear', 'muExtra']
elif channel == "electron":
    lep_systs = ['elecreco_stat', 'elecreco_syst', 'elecid_stat', 'elecid_syst', 'electrg', 'elescale', 'elesmear', 'elExtra']
else:
    lep_systs = ['muid_stat', 'muid_syst', 'muiso_stat', 'muiso_syst', 'mutrg_stat', 'mutrg_syst', 'muonscale', 'muonsmear', 'muExtra',
                 'elecreco_stat', 'elecreco_syst', 'elecid_stat', 'elecid_syst', 'electrg', 'elescale', 'elesmear', 'elExtra']

# [TAU-01/02] DeepTau2018v2p5VSjet: orthogonal decomposed sub-sources only
# (inclusive 'tauidjet', legacy aliases 'tauidjetUncert0/1', 'tauidjetSystdm*' and 0% 'tauidjetHighpt*' removed).
# 2024_Summer24 provides only DM-binned nom/up/down -> routed into tauidjetStat1dm{0,1,10,11}2024 (option A-1).
tauidjet_systs = ['tauidjetStat1dm0'+tauYear, 'tauidjetStat1dm1'+tauYear,
                  'tauidjetStat1dm10'+tauYear, 'tauidjetStat1dm11'+tauYear]
if tauYear != "2024":
    tauidjet_systs += ['tauidjetStat2dm0'+tauYear, 'tauidjetStat2dm1'+tauYear,
                       'tauidjetStat2dm10'+tauYear, 'tauidjetStat2dm11'+tauYear,
                       'tauidjetSystalleras', 'tauidjetSyst'+tauYear,
                       'tauidjetSystTESdm0'+tauYear, 'tauidjetSystTESdm1'+tauYear,
                       'tauidjetSystTESdm10'+tauYear, 'tauidjetSystTESdm11'+tauYear]

unc_cat = OrderedDict([
('all', ['xsec', 'pu', 'toppt'] + lep_systs + [
         'tauidel', 'tauidmu', 'tes'] + tauidjet_systs + [
         #'tauidjet', 'tauidel', 'tauidmu', 'tes',
         #'tauidjetUncert0', 'tauidjetUncert1', 'tauidjetSystalleras',
         #'tauidjetSyst'+tauYear, 'tauidjetSystdm0'+tauYear, 'tauidjetSystdm1'+tauYear,
         #'tauidjetSystdm10'+tauYear, 'tauidjetSystdm11'+tauYear,
         #'tauidjetHighptstat_bin1', 'tauidjetHighptstat_bin2',
         #'tauidjetHighptsyst', 'tauidjetHighptextrap',
         #'tauidel', 'tauidmu', 'tes', 'tauFFstat', 'tauFFsyst',
         'tauFFstat', 'tauFFsyst',
         'btagSFbc_correlated', 'btagSFbc_' + btag_year,
         'btagSFlight_correlated', 'btagSFlight_' + btag_year,
         'jesAbsolute', 'jesAbsolute_'+jes_year, 'jesBBEC1', 'jesBBEC1_'+jes_year,
         'jesEC2', 'jesEC2_'+jes_year, 'jesHF', 'jesHF_'+jes_year,
         'jesFlavorPureGluon', 'jesFlavorPureQuark', 'jesFlavorPureCharm', 'jesFlavorPureBottom',
         'jesRelativeBal', 'jesRelativeSample_'+jes_year, 'jer',
         'metUnclust',
         'mescale', 'renscale', 'facscale', 'isr', 'fsr', 'pdfalphas',
         'tune', 'hdamp',]),
('pu', ['pu']),
('lumi', []),
('toppt', ['toppt']),
('xsec', ['xsec']),
])

if channel == "muon":
    unc_cat['muon'] = ['muid_stat', 'muid_syst', 'muiso_stat', 'muiso_syst', 'mutrg_stat', 'mutrg_syst', 'muonscale', 'muonsmear', 'muExtra']
    unc_cat['muExtra'] = ['muExtra']
    unc_cat['muid'] = ['muid_stat', 'muid_syst']
    unc_cat['muid_stat'] = ['muid_stat']
    unc_cat['muid_syst'] = ['muid_syst']
    unc_cat['muiso'] = ['muiso_stat', 'muiso_syst']
    unc_cat['muiso_stat'] = ['muiso_stat']
    unc_cat['muiso_syst'] = ['muiso_syst']
    unc_cat['mutrg'] = ['mutrg_stat', 'mutrg_syst']
    unc_cat['mutrg_stat'] = ['mutrg_stat']
    unc_cat['mutrg_syst'] = ['mutrg_syst']
    # unc_cat['muhighpt'] = ['muhighpt']
    # unc_cat['muonhighscale'] = ['muonhighscale']
    unc_cat['muonscale'] = ['muonscale']
    unc_cat['muonsmear'] = ['muonsmear']
elif channel == "electron":
    unc_cat['electron'] = ['elecreco_stat', 'elecreco_syst', 'elecid_stat', 'elecid_syst', 'electrg', 'elescale', 'elesmear', 'elExtra']
    unc_cat['elExtra'] = ['elExtra']
    unc_cat['elecreco'] = ['elecreco_stat', 'elecreco_syst']
    unc_cat['elecreco_stat'] = ['elecreco_stat']
    unc_cat['elecreco_syst'] = ['elecreco_syst']
    unc_cat['elecid'] = ['elecid_stat', 'elecid_syst']
    unc_cat['elecid_stat'] = ['elecid_stat']
    unc_cat['elecid_syst'] = ['elecid_syst']
    unc_cat['electrg'] = ['electrg']
    unc_cat['elescale'] = ['elescale']
    unc_cat['elesmear'] = ['elesmear']
else:
    unc_cat['muon'] = ['muid_stat', 'muid_syst', 'muiso_stat', 'muiso_syst', 'mutrg_stat', 'mutrg_syst', 'muonscale', 'muonsmear', 'muExtra']
    unc_cat['electron'] = ['elecreco_stat', 'elecreco_syst', 'elecid_stat', 'elecid_syst', 'electrg', 'elescale', 'elesmear', 'elExtra']

unc_cat.update(OrderedDict([
#('tauid', ['tauidjet', 'tauidel', 'tauidmu']),
#('tauid', ['tauidjetUncert0', 'tauidjetUncert1', 'tauidjetSystalleras',
#	   'tauidjetSyst'+tauYear, 'tauidjetSystdm0'+tauYear, 'tauidjetSystdm1'+tauYear,
#	   'tauidjetSystdm10'+tauYear, 'tauidjetSystdm11'+tauYear, 'tauidjetHighpt',
#	   'tauidel', 'tauidmu']),
#('tauidjetUncert0', ['tauidjetUncert0']),
#('tauidjetUncert1', ['tauidjetUncert1']),
#('tauidjetSystalleras', ['tauidjetSystalleras']),
#('tauidjetSyst'+tauYear, ['tauidjetSyst'+tauYear]),
#('tauidjetSystdm0'+tauYear, ['tauidjetSystdm0'+tauYear]),
#('tauidjetSystdm1'+tauYear, ['tauidjetSystdm1'+tauYear]),
#('tauidjetSystdm10'+tauYear, ['tauidjetSystdm10'+tauYear]),
#('tauidjetSystdm11'+tauYear, ['tauidjetSystdm11'+tauYear]),
#('tauidjetHighptstat_bin1', ['tauidjetHighptstat_bin1']),
#('tauidjetHighptstat_bin2', ['tauidjetHighptstat_bin2']),
#('tauidjetHighptsyst', ['tauidjetHighptsyst']),
#('tauidjetHighptextrap', ['tauidjetHighptextrap']),
#('tauidjet', ['tauidjetUncert0', 'tauidjetUncert1', 'tauidjetSystalleras',
#	      'tauidjetSyst'+tauYear, 'tauidjetSystdm0'+tauYear, 'tauidjetSystdm1'+tauYear,
#	      'tauidjetSystdm10'+tauYear, 'tauidjetSystdm11'+tauYear,
#	      'tauidjetHighptstat_bin1', 'tauidjetHighptstat_bin2',
#	      'tauidjetHighptsyst', 'tauidjetHighptextrap']),
('tauid', tauidjet_systs + ['tauidel', 'tauidmu']),
]))
# [TAU-01/02] one entry per active decomposed tauidjet sub-source
for _s in tauidjet_systs:
    unc_cat[_s] = [_s]
unc_cat.update(OrderedDict([
('tauidjet', list(tauidjet_systs)),
('tauidel', ['tauidel']),
('tauidmu', ['tauidmu']),
('tes', ['tes']),
('tauFFstat', ['tauFFstat']),
('tauFFsyst', ['tauFFsyst']),
('tauFF', ['tauFFstat', 'tauFFsyst']),
('jesAbsolute', ['jesAbsolute']),
('jesAbsolute_'+jes_year, ['jesAbsolute_'+jes_year]),
('jesBBEC1', ['jesBBEC1']),
('jesBBEC1_'+jes_year, ['jesBBEC1_'+jes_year]),
('jesEC2', ['jesEC2']),
('jesEC2_'+jes_year, ['jesEC2_'+jes_year]),
('jesHF', ['jesHF']),
('jesHF_'+jes_year, ['jesHF_'+jes_year]),
('jesFlavorPureGluon', ['jesFlavorPureGluon']),
('jesFlavorPureQuark', ['jesFlavorPureQuark']),
('jesFlavorPureCharm', ['jesFlavorPureCharm']),
('jesFlavorPureBottom', ['jesFlavorPureBottom']),
('jesFlavorPure', ['jesFlavorPureGluon', 'jesFlavorPureQuark', 'jesFlavorPureCharm', 'jesFlavorPureBottom']),
('jesRelativeBal', ['jesRelativeBal']),
('jesRelativeSample_'+jes_year, ['jesRelativeSample_'+jes_year]),
('jesAll', ['jesAbsolute', 'jesAbsolute_'+jes_year, 'jesBBEC1', 'jesBBEC1_'+jes_year,
            'jesEC2', 'jesEC2_'+jes_year, 'jesHF', 'jesHF_'+jes_year,
            'jesFlavorPureGluon', 'jesFlavorPureQuark', 'jesFlavorPureCharm', 'jesFlavorPureBottom',
            'jesRelativeBal', 'jesRelativeSample_'+jes_year]),
('jer', ['jer']),
('metUnclust', ['metUnclust']),
('scale', ['mescale', 'renscale', 'facscale']),
('mescale', ['mescale']),
('renscale', ['renscale']),
('facscale', ['facscale']),
('isr', ['isr']),
('fsr', ['fsr']),
('hdamp', ['hdamp']),
('pdfalphas', ['pdfalphas']),
('tune', ['tune']),
('btagSFbc_correlated', ['btagSFbc_correlated']),
('btagSFbc_' + btag_year, ['btagSFbc_' + btag_year]),
('btagSFlight_correlated', ['btagSFlight_correlated']),
('btagSFlight_' + btag_year, ['btagSFlight_' + btag_year]),
('bAll', ['btagSFbc_correlated', 'btagSFbc_' + btag_year, 'btagSFlight_correlated', 'btagSFlight_' + btag_year]),
]))

if year == "2018":
  unc_cat['jesHEM'] = ['jesHEM']
  unc_cat['jesAll'].append('jesHEM')
  unc_cat['all'].append('jesHEM')

#Create syst yaml everytime, to avoid crash due to different treatments
with open(config_path + "config_" + year[4:] + ".yml") as f:
    lines = f.readlines()
    with open(config_path + "syst_all_" + year + ".yml", 'w+') as f1:
        write_lines = False
        for line in lines:
            if write_lines and 'plots' in line: write_lines = False
            if write_lines and line in ['\n', '\r\n']: write_lines = False
            if not write_lines: pass
            else: f1.write(line)
            if 'systematics' in line: write_lines = True

#sys.exit()

for key, value in unc_cat.items():
    print("Print yield tables with source: " + key)
    #prep for systematics
    with open(config_path + 'config_' + year[4:] + '.yml', 'r') as f:
        with open(config_path + tmp_file_name, 'w') as f1:
            syst_delete = False
            plot_delete = False
            precision_set = False
            lumi_err_found = False
            for line in f:
                if 'luminosity-error:' in line:
                    lumi_err_found = True
                    if key not in ('all', 'lumi'):
                        line = line[:line.find(':')+2] + "0.0\n"
                    elif not line.endswith('\n'):
                        line += "\n"
                    line += "  syst-only: true\n"
                if 'yields-table-numerical-precision-yields:' in line:
                    line = line[:line.find(':')+2]
                    line += "2\n"
                    precision_set = True
                if 'root:' in line:
                    line = line[:line.find(':')+2]
                    line += "'" + os.path.join(dest_path, year + "_postprocess" + options.postfix) + "'\n"
                if 'systematics' in line: syst_delete = True
                if 'plots:' in line:
                    syst_delete = False
                    plot_delete = True
                if 'legend' in line: plot_delete = False
                if syst_delete == True: continue
                if plot_delete == True: continue
                f1.write(line)
            if not precision_set:
                print(f"[ERROR] 'yields-table-numerical-precision-yields:' not found in {config_path}config_{year[4:]}.yml")
                sys.exit(1)
            if key in ('all', 'lumi') and not lumi_err_found:
                print(f"[ERROR] 'luminosity-error:' not found in {config_path}config_{year[4:]}.yml")
                sys.exit(1)

    if key == 'lumi':
        with open(config_path + tmp_file_name, "a") as f1:
            f1.writelines(plot_to_add)
            f1.write("systematics: []\n")
    else:
        with open(config_path + "syst_all_" + year + ".yml") as f:
            lines = f.readlines()
            matched_lines = []
            for line in lines:
                if any(x in line for x in value):
                    matched_lines.append(str(line))
            if not matched_lines:
                print("  Skipping source: " + key + " (not present in config)")
                continue
            with open(config_path + tmp_file_name, "a") as f1:
                f1.writelines(plot_to_add)
                f1.writelines(string_to_add + "".join(matched_lines))
    syst_postfix = key
    call(['../plotIt/plotIt', '-o ' + os.path.join(dest_path, 'figure_' + year + options.postfix), config_path + tmp_file_name, '-s', '-a'], shell=False)

    syst_raw = os.path.join(dest_path, 'figure_' + year + options.postfix, 'systematics.tex')
    if not os.path.exists(syst_raw):
        print("  Warning: " + syst_raw + " was not created, skipping")
        continue

    #Remove signals in TT specific sources
    with open(syst_raw, 'r') as f:
    #with open(os.path.join(dest_path, 'figure_' + year + options.postfix +'_org', 'systematics_' + syst_postfix + '.tex'), 'r') as f:
        with open(os.path.join(dest_path, 'figure_' + year + options.postfix, 'systematics_' + syst_postfix + '.tex'), 'w+') as f1:
            isTheorySyst = False
            isTtbarTheorySyst = False
            if key in ['scale', 'mescale', 'renscale', 'facscale', 'isr', 'fsr', 'hdamp', 'tune', 'pdfalphas', 'toppt']:
              isTheorySyst = True
            for line in f:
                isTheory = False
                if 'ttbar' in line or 'LFV' in line: isTheory = True
                #if 'ttbar' in line or 'LFV' in line or 'Single' in line: isTheory = True #To print ST theory unc
                if not isTheory and isTheorySyst and 'hline' not in line and 'Total' not in line: continue
                if (key in ['xsec', 'hdamp', 'tune', 'pdfalphas', 'toppt']) and 'LFV' in line:
                    isTtbarTheorySyst = True
                    continue
                if isTtbarTheorySyst and 'hline' in line:
                    # skip only first hline
                    isTtbarTheorySyst = False
                    continue
                if (key in ['toppt']) and ('STLFV' in line or 'ST LFV' in line): continue
                if any(str(x) in line[0] for x in list(range(1,10))): line = line[1:]
                f1.write(line)

    string_to_add = 'systematics:\n'

unc_summary = OrderedDict([
('lumi', 'Luminosity'), ('xsec', 'Cross section'), ('pu', 'Pileup'),
('toppt', 'Top pT reweighting'),
])
if channel == "electron":
    unc_summary['electron'] = 'Electron SF'
else:
    unc_summary['muon'] = 'Muon SF'

unc_summary.update(OrderedDict([
('tauid', 'Tau ID'), ('tes', 'TES'), ('tauFF', 'Tau Fake Factor'),
('jesAll', 'JES'), ('jer', 'JER'), ('metUnclust', 'Unclustered energy'),
('mescale', 'Scale $\mu$F and $\mu$R'), ('renscale', 'Scale $\mu$R'), ('facscale', 'Scale $\mu$F'),
('isr', 'ISR'), ('fsr', 'FSR'),
('hdamp', 'ME-PS matching'), ('pdfalphas', 'PDF alphaS'), ('tune', 'Underlying event'),
('bAll', 'b-tagging'), ('all', 'Total sys. unc.'),
]))

print("Generating summary table...")
#Gather all results into one summary table
template_path = "total_syst_template.tex"
#if options.DNN: template_path = os.path.join("../nanoaodframe", template_path)
if options.DNN and not os.path.exists(template_path):
    template_path = os.path.join(os.path.dirname(os.path.abspath(__file__)), "total_syst_template.tex")
with open(template_path) as f:
    lines = f.readlines()
    with open(os.path.join(dest_path, 'figure_' + year + options.postfix, 'total_syst.tex'), "w") as f1:
        for line in lines:
            if channel == "electron" and "Muon SF" in line:
                line = line.replace("Muon SF", "Electron SF")
            for key, value in unc_summary.items():
                if value == line.replace("&", "").rstrip().lstrip():
                    syst_file = os.path.join(dest_path, 'figure_' + year + options.postfix, 'systematics_' + key + '.tex')
                    if os.path.exists(syst_file):
                        with open(syst_file, 'r') as f2:
                            lines2 = f2.read().splitlines()
                            if lines2:
                                last_line = lines2[-1]
                                last_line = last_line[last_line.find("&")+1:]
                                line = line.rstrip('\n') + last_line + '\n'
            f1.write(line)
