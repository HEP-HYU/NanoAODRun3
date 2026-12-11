/*
 * TopLFVAnalyzer.cpp
 *
 *  Created on: April 9, 2020
 *      Author: Tae Jeong Kim
 *      Refactored: Jiwon Park
 */

#include "TopLFVAnalyzer.h"
#include "utility.h"
#include <algorithm>
#include <fstream>


TopLFVAnalyzer::TopLFVAnalyzer(TTree *t, std::string outfilename, std::string year, std::string ch, std::string syst, std::string jsonfname, bool applytauFF, string globaltag, int nthreads)
:NanoAODAnalyzerrdframe(t, outfilename, year, ch, syst, jsonfname, globaltag, nthreads), _applytauFF(applytauFF)
{
    cout << "<< Start Process NanoAOD >>" << endl;

    if(syst.find("jes") != std::string::npos or syst.find("jer") != std::string::npos or syst.find("metUnclust") != std::string::npos or
            syst.find("tes") != std::string::npos or syst.find("hdamp") != std::string::npos or syst.find("tune") != std::string::npos or
            syst.find("muonscale") != std::string::npos or syst.find("muonsmear") != std::string::npos or
            syst.find("elescale") != std::string::npos or syst.find("elesmear") != std::string::npos or
            syst.find("muonhighscale") != std::string::npos) {
        ext_syst = true;
    }
    cout << "syst: " << _syst << endl;

    tauYear = _year;

    if (_outfilename.find("Tau-LFV-") != std::string::npos) {
        _isSignal = true;
        cout << "Input file is LFV signal" <<endl;
    } else {
        _isSignal = false;
    }
    if (_ch.find("muon") != std::string::npos){
        cout << "muon channel" << endl;
        _isMuonCh = true;
    } else{
        cout << "electron channel" << endl;
        _isMuonCh = false;
    }
}

// Dead code: b-tag SF changed from Shape to Fixed WP (Method 1a), so b-tag normalization is no longer used.
/*
void TopLFVAnalyzer::defineBTagNormalization(){
    if (_isData) return;
    std::string lepWeight = "";
    std::string preBTagCut = "";
    if (_isMuonCh) {
        lepWeight = "muonWeightId[0] * muonWeightIso[0] * muonWeightTrg[0]";
        preBTagCut = "nmuonpass == 1 && nvetoelepass == 0 && nvetomuons == 0 && "
                     "ncleantaupass == 1 && Muon_charge[0] * Tau_charge[0] < 0 && "
                     "ncleanjetspass >= 3 && PV_npvsGood > 0";
    } else {
        lepWeight = "elecWeightReco[0] * elecWeightId[0] * elecWeightTrg[0]";
        preBTagCut = "nelepass == 1 && nvetoelepass == 0 && nvetomuons == 0 && "
                     "ncleantaupass == 1 && Electron_charge[0] * Tau_charge[0] < 0 && "
                     "ncleanjetspass >= 3 && PV_npvsGood > 0";
    }

    const std::string baseWeight = "double(unitGenWeight * TopPtWeight[0] * puWeight[0] * " +
                                   lepWeight +
                                   " * tauWeightIdVsJet[0][0] * tauWeightIdVsEl[0][0] * tauWeightIdVsMu[0][0])";

    auto df_tmp = _rlm.Define("_btagNormBaseWeight", baseWeight).Filter(preBTagCut);
    auto njet_col = df_tmp.Take<int>("ncleanjetspass");
 
    auto w_nom_col = df_tmp.Take<double>("_btagNormBaseWeight");
    auto btag_col = df_tmp.Take<floats>("btagWeight");


    const size_t minBTagVars = 17;
    std::map<int, float> sum_nominal;
    std::map<int, floats> sum_btag;
    for (size_t i = 0; i < njet_col->size(); ++i) {
        const int njet = (*njet_col)[i];
        const float w_nom = (*w_nom_col)[i];
        const floats &btag_weights = (*btag_col)[i];
        const size_t nBTagVars = std::max(minBTagVars, size_t(btag_weights.size()));

        sum_nominal[njet] += w_nom;
        if (sum_btag[njet].size() < nBTagVars){
            sum_btag[njet].resize(nBTagVars, 0.0);
        }
        for (size_t ivar = 0; ivar < nBTagVars; ++ivar){
            const float btag_weight = ivar < btag_weights.size() ? btag_weights[ivar] : 1.0;
            sum_btag[njet][ivar] += w_nom * btag_weight;
        }
    }

    std::map<int, floats> norm_factors;
    for (auto &kv : sum_nominal) {
        const int njet = kv.first;
        const float numerator = sum_nominal[njet];
        floats norms;
        norms.reserve(sum_btag[njet].size());

        for(size_t ivar=0; ivar<sum_btag[njet].size(); ++ivar){
            const float denom = sum_btag[njet][ivar];
            const float norm = denom != 0.0 ? numerator / denom : 1.0;
            norms.emplace_back(norm);
        }

        norm_factors[njet] = norms;
        std::cout << "BTag norm factor njet = " << njet;
        for (size_t ivar=0; ivar<norms.size(); ++ivar){
            std::cout << " [" << ivar << "]=" << norms[ivar];
        }
        std::cout << std::endl;
    }

    auto getBTagNorm = [norm_factors, minBTagVars](int njet)->floats {
        auto it = norm_factors.find(njet);
        if (it != norm_factors.end()) return it->second;

        floats out(minBTagVars, 1.0f);
        return out;
    };

    auto applyBTagNorm = [minBTagVars](floats &weights, floats &norms)->floats {
        floats out;

        const size_t nBTagVars = std::max({size_t(weights.size()), size_t(norms.size()), minBTagVars});
        out.reserve(nBTagVars);
        
        for (size_t ivar=0; ivar<nBTagVars; ++ivar){
            const float weight = ivar < weights.size() ? weights[ivar] : 1.0;
            const float norm = ivar < norms.size() ? norms[ivar] : 1.0;
            out.emplace_back(weight * norm);
        }

        return out;
    };

    defineVar("btagNorm", getBTagNorm, {"ncleanjetspass"});
    defineVar("btagWeightNorm", applyBTagNorm, {"btagWeight", "btagNorm"});
}
*/

void TopLFVAnalyzer::defineObjectSelection(){
    if (_isData && !_jsonOK) {
        std::string msg = "[ERROR] TopLFVAnalyzer: Data processing requires a valid Golden JSON file, but no valid JSON was loaded!";
        std::cerr << msg << std::endl;
        throw std::runtime_error(msg);
    }

    // ── Load analysis configuration (static cache, read once per process) ────
    // All physics thresholds are defined in data/config/analysis_config.json.
    // Values were verified against previous hardcoded literals (Python PASS).
    static bool cfg_loaded = false;
    static std::string s_vetomuon, s_vetoelec, s_jetcut, s_taucut;
    static std::string s_mu_vsjet, s_mu_vsmu, s_mu_vse;
    static std::string s_el_vsjet, s_el_vsmu, s_el_vse;
    static std::map<std::string, float> s_btagcut_map;
    static std::string s_btagMap, s_btagMapLight;
    static std::string s_btagMap2024, s_btagMapLight2024;  // 2024-specific (UParTAK4_comb/light)

    if (!cfg_loaded) {
        const std::string cfgPath = "data/config/analysis_config.json";
        std::ifstream fin(cfgPath);
        if (!fin.good()) {
            std::string msg = "[ERROR] defineObjectSelection: cannot open " + cfgPath + " — aborting";
            std::cerr << msg << std::endl;
            throw std::runtime_error(msg);
        }
        Json::Value root;
        fin >> root;

        const auto &sel  = root["object_selection"];
        const auto &dtau = root["deeptau_wp"];
        const auto &bt   = root["btag"];

        s_vetomuon     = sel["muon_veto_cut"].asString();
        s_vetoelec     = sel["electron_veto_cut"].asString();
        s_jetcut       = sel["jet_cut"].asString();
        s_taucut       = sel["tau_cut"].asString();
        s_mu_vsjet     = dtau["muon_ch"]["vsjet"].asString();
        s_mu_vsmu      = dtau["muon_ch"]["vsmu"].asString();
        s_mu_vse       = dtau["muon_ch"]["vse"].asString();
        s_el_vsjet     = dtau["electron_ch"]["vsjet"].asString();
        s_el_vsmu      = dtau["electron_ch"]["vsmu"].asString();
        s_el_vse       = dtau["electron_ch"]["vse"].asString();
        if (bt["wp_medium"].isObject()) {
            for (auto const& id : bt["wp_medium"].getMemberNames()) {
                s_btagcut_map[id] = bt["wp_medium"][id].asFloat();
            }
        }
        s_btagMap           = bt["tagger_run3"].asString();        // "particleNet_comb"
        s_btagMapLight      = bt["tagger_light_run3"].asString();  // "particleNet_light"
        s_btagMap2024       = bt["tagger_2024"].asString();        // "UParTAK4_comb"
        s_btagMapLight2024  = bt["tagger_light_2024"].asString();  // "UParTAK4_light"
        cfg_loaded = true;
    }

    std::string cut  = "onlyveto";

    std::string btagYear = "";
    std::string btagEra  = "";
    std::string btagMap      = s_btagMap;       // particleNet_comb for 2022/23
    std::string btagMapLight = s_btagMapLight;  // particleNet_light for 2022/23
    if (_isRun22) {
        tauYear  = "2022_preEE";
        btagYear = "2022_Summer22";
        btagEra  = "2022_Summer22";
    } else if (_isRun22EE) {
        tauYear  = "2022_postEE";
        btagYear = "2022_Summer22EE";
        btagEra  = "2022_Summer22EE";
    } else if (_isRun23) {
        tauYear  = "2023_preBPix";
        btagYear = "2023_Summer23";
        btagEra  = "2023_Summer23";
    } else if (_isRun23BPix) {
        tauYear  = "2023_postBPix";
        btagYear = "2023_Summer23BPix";
        btagEra  = "2023_Summer23BPix";
    } else if (_isRun24){
        tauYear      = "2024";
        btagYear     = "2024_Summer24";
        btagEra      = "2024_Summer24";
        // 2024 uses UParTAK4: comb for b/c jets, light for light jets
        btagMap      = s_btagMap2024;       // "UParTAK4_comb"
        btagMapLight = s_btagMapLight2024;  // "UParTAK4_light"
    }
    if (btagEra.empty() || !s_btagcut_map.count(btagEra) || s_btagcut_map[btagEra] <= 0.0f) {
        std::string msg = "[ERROR] defineObjectSelection: Missing or invalid btag.wp_medium for era '" +
                          btagEra + "' (year='" + _year + "') in data/config/analysis_config.json";
        std::cerr << msg << std::endl;
        throw std::runtime_error(msg);
    }
    _btagcut = s_btagcut_map[btagEra];
    float btagcut = _btagcut;

    // MET unclustered energy variation:
    // NanoAOD pre-computes PuppiMET_ptUnclusteredUp/Down and PuppiMET_phiUnclusteredUp/Down.
    // Because SkimEvents applies MET XY-corrections to nominal PuppiMET_pt/phi (2022-2023BPix)
    // but not to the raw UnclusteredUp/Down branches, we extract the pure 2D unclustered
    // shift vector 0.5 * (Vec(UnclUp) - Vec(UnclDown)) and add +/- delta to the nominal
    // XY-corrected PuppiMET BEFORE any downstream variable (lepMET_mt, st_met, etc.).
    if (!_isData && (_syst.find("metUnclustup") != std::string::npos || _syst.find("metUnclustdown") != std::string::npos)) {
        const double unclSign = (_syst.find("metUnclustup") != std::string::npos) ? +1.0 : -1.0;
        auto shiftUnclPt = [unclSign](float pt_nom, float phi_nom, float pt_up, float phi_up, float pt_dn, float phi_dn) -> float {
            double dpx = 0.5 * (pt_up * std::cos(phi_up) - pt_dn * std::cos(phi_dn));
            double dpy = 0.5 * (pt_up * std::sin(phi_up) - pt_dn * std::sin(phi_dn));
            double px  = pt_nom * std::cos(phi_nom) + unclSign * dpx;
            double py  = pt_nom * std::sin(phi_nom) + unclSign * dpy;
            return static_cast<float>(std::sqrt(px * px + py * py));
        };
        auto shiftUnclPhi = [unclSign](float pt_nom, float phi_nom, float pt_up, float phi_up, float pt_dn, float phi_dn) -> float {
            double dpx = 0.5 * (pt_up * std::cos(phi_up) - pt_dn * std::cos(phi_dn));
            double dpy = 0.5 * (pt_up * std::sin(phi_up) - pt_dn * std::sin(phi_dn));
            double px  = pt_nom * std::cos(phi_nom) + unclSign * dpx;
            double py  = pt_nom * std::sin(phi_nom) + unclSign * dpy;
            return static_cast<float>(std::atan2(py, px));
        };
        _rlm = _rlm.Define("PuppiMET_pt_uncl_base",  "PuppiMET_pt")
                   .Define("PuppiMET_phi_uncl_base", "PuppiMET_phi")
                   .Redefine("PuppiMET_pt",  shiftUnclPt,
                             {"PuppiMET_pt_uncl_base", "PuppiMET_phi_uncl_base",
                              "PuppiMET_ptUnclusteredUp", "PuppiMET_phiUnclusteredUp",
                              "PuppiMET_ptUnclusteredDown", "PuppiMET_phiUnclusteredDown"})
                   .Redefine("PuppiMET_phi", shiftUnclPhi,
                             {"PuppiMET_pt_uncl_base", "PuppiMET_phi_uncl_base",
                              "PuppiMET_ptUnclusteredUp", "PuppiMET_phiUnclusteredUp",
                              "PuppiMET_ptUnclusteredDown", "PuppiMET_phiUnclusteredDown"});
        cout << "[metUnclust] Applied 2D Unclustered Energy shift (" << (unclSign > 0.0 ? "UP" : "DOWN")
             << ") onto XY-corrected PuppiMET_pt/phi" << endl;
    }

    if (_isMuonCh){
        applyMuonScaleSmearing();
        // Re-apply analysis signal muon pT threshold (> 50 GeV) after S&S variations
        // so MC events in the Skim buffer zone (45 < pT <= 50 GeV) migrate across 50 GeV.
        _rlm = _rlm.Define("muon_pt50_mask", "Muon_pt > 50.0f")
                   .Redefine("Muon_pt",     "Muon_pt[muon_pt50_mask]")
                   .Redefine("Muon_eta",    "Muon_eta[muon_pt50_mask]")
                   .Redefine("Muon_phi",    "Muon_phi[muon_pt50_mask]")
                   .Redefine("Muon_mass",   "Muon_mass[muon_pt50_mask]")
                   .Redefine("Muon_charge", "Muon_charge[muon_pt50_mask]")
                   .Redefine("nmuonpass",   "int(Muon_pt.size())");
        if (isDefined("Muon_pfRelIso04_all")) _rlm = _rlm.Redefine("Muon_pfRelIso04_all", "Muon_pfRelIso04_all[muon_pt50_mask]");
        if (isDefined("Muon_pt_uncor"))       _rlm = _rlm.Redefine("Muon_pt_uncor",       "Muon_pt_uncor[muon_pt50_mask]");
        if (isDefined("Muon_tightId"))        _rlm = _rlm.Redefine("Muon_tightId",        "Muon_tightId[muon_pt50_mask]");
        if (isDefined("Muon_looseId"))        _rlm = _rlm.Redefine("Muon_looseId",        "Muon_looseId[muon_pt50_mask]");
        if (isDefined("Muon_nTrackerLayers")) _rlm = _rlm.Redefine("Muon_nTrackerLayers", "Muon_nTrackerLayers[muon_pt50_mask]");
        if (isDefined("lep4vecs"))            _rlm = _rlm.Redefine("lep4vecs", ::gen4vec, {"Muon_pt", "Muon_eta", "Muon_phi", "Muon_mass"});
        else                                  _rlm = _rlm.Define("lep4vecs",   ::gen4vec, {"Muon_pt", "Muon_eta", "Muon_phi", "Muon_mass"});
        if (!_isData) {
            std::string muonid = "NUM_TightID_DEN_TrackerMuons";
            std::string muoniso = "NUM_TightPFIso_DEN_TightID";
            std::string muonhlt = "NUM_IsoMu24_or_Mu50_or_CascadeMu100_or_HighPtTkMu100_DEN_CutBasedIdTight_and_PFIsoTight";
            calculateMuonSF(muonid, muoniso, muonhlt);
        }
        selectElectrons(cut, s_vetoelec);
        selectTaus(s_taucut, tauYear, s_mu_vsjet, s_mu_vsmu, s_mu_vse); //VSjet VTight, VSmu Tight, VSe VVLoose
    } else {
        applyElectronScaleSmearing();
        // Re-apply analysis signal electron pT threshold (> 50 GeV) after S&S variations
        // so MC events in the Skim buffer zone (45 < pT <= 50 GeV) migrate across 50 GeV.
        _rlm = _rlm.Define("ele_pt50_mask", "Electron_pt > 50.0f")
                   .Redefine("Electron_pt",     "Electron_pt[ele_pt50_mask]")
                   .Redefine("Electron_eta",    "Electron_eta[ele_pt50_mask]")
                   .Redefine("Electron_phi",    "Electron_phi[ele_pt50_mask]")
                   .Redefine("Electron_mass",   "Electron_mass[ele_pt50_mask]")
                   .Redefine("Electron_charge", "Electron_charge[ele_pt50_mask]")
                   .Redefine("nelepass",        "int(Electron_pt.size())");
        if (isDefined("Electron_pfRelIso03_all")) _rlm = _rlm.Redefine("Electron_pfRelIso03_all", "Electron_pfRelIso03_all[ele_pt50_mask]");
        if (isDefined("Electron_deltaEtaSC"))     _rlm = _rlm.Redefine("Electron_deltaEtaSC",     "Electron_deltaEtaSC[ele_pt50_mask]");
        if (isDefined("Electron_r9"))             _rlm = _rlm.Redefine("Electron_r9",             "Electron_r9[ele_pt50_mask]");
        if (isDefined("Electron_seedGain"))       _rlm = _rlm.Redefine("Electron_seedGain",       "Electron_seedGain[ele_pt50_mask]");
        if (isDefined("Electron_pt_uncor"))       _rlm = _rlm.Redefine("Electron_pt_uncor",       "Electron_pt_uncor[ele_pt50_mask]");
        if (isDefined("lep4vecs"))                _rlm = _rlm.Redefine("lep4vecs", ::gen4vec, {"Electron_pt", "Electron_eta", "Electron_phi", "Electron_mass"});
        else                                      _rlm = _rlm.Define("lep4vecs",   ::gen4vec, {"Electron_pt", "Electron_eta", "Electron_phi", "Electron_mass"});
        if (!_isData) {
            std::string elecFile = "";
            std::string elecYear = "";
            if (_isRun22) {
                elecFile = "2022_Summer22";
                elecYear = "2022Re-recoBCD";
            } else if (_isRun22EE) {
                elecFile = "2022_Summer22EE";
                elecYear = "2022Re-recoE+PromptFG";
            } else if (_isRun23) {
                elecFile = "2023_Summer23";
                elecYear = "2023PromptC";
            } else if (_isRun23BPix) {
                elecFile = "2023_Summer23BPix";
                elecYear = "2023PromptD";
            } else if (_isRun24) {
                elecFile = "2024_Summer24";
                elecYear = "2024Prompt";
            }
            calculateElectronSF(elecFile, elecYear);
        }
        selectMuons(cut, s_vetomuon);
        selectTaus(s_taucut, tauYear, s_el_vsjet, s_el_vsmu, s_el_vse); //VSjet VTight, VSmu VLoose, VSe Tight
    }
    selectJets(s_jetcut);
    if (!_isData){
        topPtReweight();
        applyBSFs(btagYear, btagMap, btagMapLight, btagcut);
    }
}


// Define your cuts here
void TopLFVAnalyzer::defineCuts() {
    if (_isMuonCh) {
        cout << "muon channel" << endl;
        addCuts("nmuonpass == 1 && nvetoelepass == 0 && nvetomuons == 0 && PV_npvsGood > 0", "0");
    } else {
        cout << "electron channel" << endl;
        addCuts("nelepass == 1 && nvetoelepass == 0 && nvetomuons == 0 && PV_npvsGood > 0", "0");
    }

    addCuts("ncleantaupass == 1", "00");

    // genuine taus
    //if (_isSignal or _syst == "data") {
    //    addCuts("ncleantaupass == 1", "00");
    //} else {
    //    addCuts("ncleantaupass == 1 && Tau_pt_gen.size()>0", "00");
    //}
    // fake taus
    //addCuts("ncleantaupass == 1 && Tau_pt_gen.size()==0", "00");


    addCuts("leptau_charge < 0", "000");
    addCuts("ncleanjetspass >= 3", "0000");
    addCuts("ncleanbjetspass == 1", "00000");
}

void TopLFVAnalyzer::defineMoreVars() {
    defineKinematicVars();     // 4-vectors, ΔR, MT, ST^MET, top reco, object branches
    defineWeightVars();        // nominal & systematic eventWeight definitions
    storeOutputBranches();     // addVartoStore calls
}

void TopLFVAnalyzer::defineKinematicVars() {
    defineVar("lepvec", ::select_leadingvec, {"lep4vecs"});
    defineVar("lepMET_mt", ::calculate_MT, {"lep4vecs","PuppiMET_pt","PuppiMET_phi"});
    
    defineVar("tauvec", ::select_leadingvec, {"cleantau4vecs"});
    defineVar("leptau_mass", ::calculate_invMass, {"lepvec","tauvec"});
    defineVar("leptau_dEta", ::calculate_deltaEta, {"lepvec","tauvec"});
    defineVar("leptau_dPhi", ::calculate_deltaPhi, {"lepvec","tauvec"});
    defineVar("leptau_dR", ::calculate_deltaR, {"lepvec","tauvec"});

    // Temporary solution to blind low mutau mass
    if (_syst == "data") {
        addVar({"leptau_mass_blind", "(leptau_mass < 100) ? -1.0 : leptau_mass"});
    } else {
        addVar({"leptau_mass_blind", "leptau_mass"});
    }
    
    //Adding unc for muon SF to top phase space: done in plotit and combine tool
    //defineVar("muonWeightId", ::addMuonUnc, {"muonWeightId"});
    //defineVar("muonWeightIso", ::addMuonUnc, {"muonWeightIso"});
    //defineVar("muonWeightTrg", ::addMuonUnc, {"muonWeightTrg"});

    // isFakeTau: true when the selected tau is a jet->tau_h fake (genPartFlav == 0; excludes 1..5).
    // In data _isData guard below keeps it safe; in MC Tau_pt_gen is filled by selectTaus.
    if (!_isData) {
        addVar({"isFakeTau", "!(Tau_pt_gen.size()>0)"});
    } else {
        addVar({"isFakeTau", "false"});
    }

    // Tau fake factor branches — always define (stub = 1.0) so addVartoStore("tauFF.*")
    // doesn't fail on the no-FF code path.  The real functors are wired below only when
    // _applytauFF is true.
    if (!_applytauFF || _isData || _isSignal) {
        addVar({"tauFF",        "1.0", ""});
        addVar({"tauFFstatup",  "1.0", ""});
        addVar({"tauFFstatdown","1.0", ""});
        addVar({"tauFFsystup",  "1.0", ""});
        addVar({"tauFFsystdown","1.0", ""});
        addVar({"unitGenWeightFF", "unitGenWeight", ""});
    } else {
        auto tauFF_nom      = tauFFfunctor(tauYear, _ch, "nom",  0);
        auto tauFF_statup   = tauFFfunctor(tauYear, _ch, "stat", 1);
        auto tauFF_statdown = tauFFfunctor(tauYear, _ch, "stat",-1);
        auto tauFF_systup   = tauFFfunctor(tauYear, _ch, "syst", 1);
        auto tauFF_systdown = tauFFfunctor(tauYear, _ch, "syst",-1);
        defineVar("tauFF",        tauFF_nom,      {"Tau_pt", "Tau_pt_gen", "Tau_decayMode"});
        defineVar("tauFFstatup",  tauFF_statup,   {"Tau_pt", "Tau_pt_gen", "Tau_decayMode"});
        defineVar("tauFFstatdown",tauFF_statdown, {"Tau_pt", "Tau_pt_gen", "Tau_decayMode"});
        defineVar("tauFFsystup",  tauFF_systup,   {"Tau_pt", "Tau_pt_gen", "Tau_decayMode"});
        defineVar("tauFFsystdown",tauFF_systdown, {"Tau_pt", "Tau_pt_gen", "Tau_decayMode"});

        // Redefine unitGenWeight so all downstream event weights automatically incorporate tauFF
        _rlm = _rlm.Redefine("unitGenWeight", "unitGenWeight * tauFF");
        addVar({"unitGenWeightFF", "unitGenWeight", ""});
    }

    if (_isMuonCh) {
        addVar({"Muon1_pt",     "Muon_pt[0]",     ""});
        addVar({"Muon1_eta",    "Muon_eta[0]",    ""});
        addVar({"Muon1_mass",   "Muon_mass[0]",   ""});
        addVar({"Muon1_charge", "Muon_charge[0]", ""});
    } else {
        addVar({"Electron1_pt",     "Electron_pt[0]",     ""});
        addVar({"Electron1_eta",    "Electron_eta[0]",    ""});
        addVar({"Electron1_mass",   "Electron_mass[0]",   ""});
        addVar({"Electron1_charge", "Electron_charge[0]", ""});
    }

    addVar({"Tau1_pt",        "Tau_pt[0]",        ""});
    addVar({"Tau1_eta",       "Tau_eta[0]",       ""});
    addVar({"Tau1_mass",      "Tau_mass[0]",      ""});
    addVar({"Tau1_charge",    "Tau_charge[0]",    ""});
    addVar({"Tau1_decayMode", "Tau_decayMode[0]", ""});
    addVar({"Tau1_genPartFlav", _isData ? "-1" : "int(Tau_genPartFlav[0])", ""});

    if (_isMuonCh) {
        addVar({"leptau_charge", "Muon1_charge * Tau1_charge", ""});
    } else {
        addVar({"leptau_charge", "Electron1_charge * Tau1_charge", ""});
    }

    // NanoAODv12 (22/23 eras) does not have UParTAK4 tagger branches in the skim output.
    // Use PNet equivalents for pre-2024; keep UParTAK4 for v15_2024.
    const std::string bTagCol    = _isRun24 ? "Jet_btagUParTAK4B"   : "Jet_btagPNetB";
    const std::string bTagColCvB = _isRun24 ? "Jet_btagUParTAK4CvB" : "Jet_btagPNetCvB";
    const std::string bTagColCvL = _isRun24 ? "Jet_btagUParTAK4CvL" : "Jet_btagPNetCvL";

    addVar({"Jet1_pt",   "Jet_pt[0]",   ""});
    addVar({"Jet1_eta",  "Jet_eta[0]",  ""});
    addVar({"Jet1_mass", "Jet_mass[0]", ""});
    addVar({"Jet1_btagPNetB", bTagCol + "[0]", ""});

    // Use centralized _btagcut loaded from analysis_config.json in defineObjectSelection
    if (_btagcut <= 0.0f || !std::isfinite(_btagcut)) {
        std::string msg = "[ERROR] defineKinematicVars: Uninitialized or invalid _btagcut (" +
                          std::to_string(_btagcut) + ") for year=" + _year;
        std::cerr << msg << std::endl;
        throw std::runtime_error(msg);
    }
    const std::string bWP = std::to_string(_btagcut);

    addVar({"Jet1_btagUParTAK4B",   bTagCol + "[0]",    ""});
    addVar({"Jet1_btagUParTAK4CvB", bTagColCvB + "[0]", ""});
    addVar({"Jet1_btagUParTAK4CvL", bTagColCvL + "[0]", ""});
    addVar({"Jet1_btag", bTagCol + "[0] > " + bWP, ""});

    addVar({"Jet2_pt",   "Jet_pt[1]",   ""});
    addVar({"Jet2_eta",  "Jet_eta[1]",  ""});
    addVar({"Jet2_mass", "Jet_mass[1]", ""});
    addVar({"Jet2_btagPNetB",        bTagCol + "[1]",    ""});
    addVar({"Jet2_btagUParTAK4B",   bTagCol + "[1]",    ""});
    addVar({"Jet2_btagUParTAK4CvB", bTagColCvB + "[1]", ""});
    addVar({"Jet2_btagUParTAK4CvL", bTagColCvL + "[1]", ""});
    addVar({"Jet2_btag", bTagCol + "[1] > " + bWP, ""});

    addVar({"Jet3_pt",   "Jet_pt[2]",   ""});
    addVar({"Jet3_eta",  "Jet_eta[2]",  ""});
    addVar({"Jet3_mass", "Jet_mass[2]", ""});
    addVar({"Jet3_btagPNetB",        bTagCol + "[2]",    ""});
    addVar({"Jet3_btagUParTAK4B",   bTagCol + "[2]",    ""});
    addVar({"Jet3_btagUParTAK4CvB", bTagColCvB + "[2]", ""});
    addVar({"Jet3_btagUParTAK4CvL", bTagColCvL + "[2]", ""});
    addVar({"Jet3_btag", bTagCol + "[2] > " + bWP, ""});

    addVar({"bJet1_pt",   "bJet_pt[0]",   ""});
    addVar({"bJet1_eta",  "bJet_eta[0]",  ""});
    addVar({"bJet1_mass", "bJet_mass[0]", ""});
    // Additional angular/btag branches for DNN
    addVar({"bJet1_phi",       "bJet_phi[0]",   ""});
    const std::string bJetTagCol = _isRun24 ? "bJet_btagUParTAK4B" : "bJet_btagPNetB";
    addVar({"bJet1_btagScore", bJetTagCol + "[0]", ""});

    // Lepton and tau phi (angular inputs for DNN)
    if (_isMuonCh) {
        addVar({"Lep1_phi", "Muon_phi[0]", ""});
    } else {
        addVar({"Lep1_phi", "Electron_phi[0]", ""});
    }
    addVar({"Tau1_phi", "Tau_phi[0]", ""});

    //if (_syst == "data") {
    //    defineVar("tauWeightIdVsJetFIX", ::fixtausf, {"tauWeightIdVsJet", "Tau_pt"});
    //}

    // Reconstruction
    defineVar("top_reco_whad", ::top_reconstruction_STLFV, {"cleanjet4vecs","cleanbjet4vecs","lep4vecs","cleantau4vecs"});
    addVar({"chi2", "top_reco_whad[0]",""});
    addVar({"chi2_SMW_mass", "top_reco_whad[1]",""});
    addVar({"chi2_SMTop_mass", "top_reco_whad[2]",""});
    addVar({"chi2_wjet1_idx", "top_reco_whad[3]",""});
    addVar({"chi2_wjet2_idx", "top_reco_whad[4]",""});
    addVar({"chi2_SMW", "top_reco_whad[5]",""});
    addVar({"chi2_SMTop", "top_reco_whad[6]",""});
    addVar({"chi2_SMTop_pt", "top_reco_whad[7]",""});

    defineVar("top_reco_prod", ::top_reco_products_STLFV, {"cleanjet4vecs","lep4vecs","cleantau4vecs","top_reco_whad"});
    addVar({"chi2_wqq_dEta","top_reco_prod[0]",""});
    addVar({"chi2_wqq_dPhi","top_reco_prod[1]",""});
    addVar({"chi2_wqq_dR","top_reco_prod[2]",""});

    // ─── DNN kinematic variables ────────────────────────────────────────────
    // Defined after top_reco so that lepvec/tauvec/bjetvec are available.
    // bjetvec: select leading b-jet four-vector (same as tauvec pattern).
    defineVar("bjetvec", ::select_leadingvec, {"cleanbjet4vecs"});

    defineVar("lepMET_dPhi", ::dPhi_MET, {"lepvec", "PuppiMET_phi"});
    defineVar("tauMET_dPhi", ::dPhi_MET, {"tauvec", "PuppiMET_phi"});
    defineVar("lepbjet_dR", ::calculate_deltaR, {"lepvec", "bjetvec"});
    defineVar("taubjet_dR", ::calculate_deltaR, {"tauvec", "bjetvec"});
    //defineVar("dPhi_lep_MET", ::dPhi_MET, {"lepvec", "PuppiMET_phi"});
    //defineVar("dPhi_tau_MET", ::dPhi_MET, {"tauvec", "PuppiMET_phi"});
    //defineVar("dR_lep_bjet", ::calculate_deltaR, {"lepvec", "bjetvec"});
    //defineVar("dR_tau_bjet", ::calculate_deltaR, {"tauvec", "bjetvec"});

    // Three-body invariant mass m(lep+τ+b1): non-resonant pairing in TT LFV and SM tt̄
    // (b-jet originates from the partner SM top), while ST LFV develops a hard high-ŝ recoil tail.
    defineVar("leptaubjet1_mass", ::invMass3, {"lepvec", "tauvec", "bjetvec"});

    // S_T^MET: in EXO-19-016, defined by pt1+pt2+ptj1+met where pt1,2 come from taus
    if (_isMuonCh){
        defineVar("st_met", ::st_met, {"Muon_pt", "Tau_pt", "Jet_pt", "PuppiMET_pt"});
    } else {
        defineVar("st_met", ::st_met, {"Electron_pt", "Tau_pt", "Jet_pt", "PuppiMET_pt"});
    }

}

void TopLFVAnalyzer::defineWeightVars() {
    // EventWeights
    // Calculate product of weights and store for systematic study
    // External systs: JES (+btag) (14), JER(2), TES(2), hdamp(2), TuneCP5(2)
    // Weights systs: genWeight(1), PU(2), btag(16), muon Id(2)/Iso(2)/Trg(2), tauId(18+2*2), ME scale(6), PS scale(ISR 2, FSR 2), PDF(102, or 2)
    // Not implemented: EEprefire, top pt reweighting,
    // eventWeight_xx : xxweight
    // eventWeight__xx: xx unc.



    addVar({"eventWeight_no", "1.0"});
    if (_syst == "data") {
        addVar({"eventWeight", "1.0"});
        addVar({"eventWeight_notau", "1.0"});
        addVar({"eventWeight_notoppt", "1.0"});
        addVar({"eventWeight_notau_nobtag", "1.0"}); //didn't want to duplicate entry...
        addVar({"eventWeight_nobtag", "1.0"});
    } else {
        // Fixed-WP b-tag SF: no normalization needed.
        // btagWeight[0] = central event weight (product of SF over all tagged jets).
        addVar({"eventWeight_genpu", "unitGenWeight * TopPtWeight[0] * puWeight[0]"});
        if (_isMuonCh){
            addVar({"eventWeight_lep", "muonWeightId[0] * muonWeightIso[0] * muonWeightTrg[0]"});
        } else {
            addVar({"eventWeight_lep", "elecWeightReco[0] * elecWeightId[0] * elecWeightTrg[0]"});
        }
        addVar({"eventWeight_tau", "tauWeightIdVsJet[0][0] * tauWeightIdVsEl[0][0] * tauWeightIdVsMu[0][0]"});
        addVar({"eventWeight_genpumu", "eventWeight_genpu * eventWeight_lep"});
        addVar({"eventWeight_notau_nobtag", "eventWeight_genpumu"}); //didn't want to duplicate entry...
        addVar({"eventWeight_genputau", "eventWeight_genpu * eventWeight_tau"});
        addVar({"eventWeight_nobtag", "eventWeight_genpu * eventWeight_lep * eventWeight_tau"});
        addVar({"eventWeight_nopu", "unitGenWeight * TopPtWeight[0] * eventWeight_lep * eventWeight_tau * btagWeight[0]"});
        // L1 prefire reweighting is not needed in Run 3 (L1 DPG recommendation)
        //addVar({"eventWeight_noprefire", "unitGenWeight * TopPtWeight[0] * puWeight[0] * eventWeight_lep * eventWeight_tau * btagWeight[0]"});
        addVar({"eventWeight_notoppt", "unitGenWeight * puWeight[0] * eventWeight_lep * eventWeight_tau * btagWeight[0]"});

        addVar({"eventWeight",         "eventWeight_nobtag * btagWeight[0]"});
        addVar({"eventWeight_notau",   "eventWeight_genpumu * btagWeight[0]"});

        if (_syst == "" or _syst == "nosyst" or ext_syst) {
            // nosyst / ext_syst: only nominal weights needed, no additional weight variations.
            // No additional addVar calls needed here.
        } else {

            addVar({"eventWeight__puup", "eventWeight_nopu * puWeight[1]"});
            addVar({"eventWeight__pudown", "eventWeight_nopu * puWeight[2]"});
            addVar({"eventWeight__topptup",   "eventWeight_nobtag * btagWeight[0] * TopPtWeight[1] / TopPtWeight[0]"});
            addVar({"eventWeight__topptdown", "eventWeight_nobtag * btagWeight[0] * TopPtWeight[2] / TopPtWeight[0]"});
            // Lepton SF variations — muon channel
            if (_isMuonCh) {
                //addVar({"eventWeight__muidup",     "eventWeight_genputau * muonWeightId[1] * muonWeightIso[0] * muonWeightTrg[0] * btagWeight[0]"});
                //addVar({"eventWeight__muiddown",   "eventWeight_genputau * muonWeightId[2] * muonWeightIso[0] * muonWeightTrg[0] * btagWeight[0]"});
                //addVar({"eventWeight__muisoup",    "eventWeight_genputau * muonWeightId[0] * muonWeightIso[1] * muonWeightTrg[0] * btagWeight[0]"});
                //addVar({"eventWeight__muisodown",  "eventWeight_genputau * muonWeightId[0] * muonWeightIso[2] * muonWeightTrg[0] * btagWeight[0]"});
                //addVar({"eventWeight__mutrgup",    "eventWeight_genputau * muonWeightId[0] * muonWeightIso[0] * muonWeightTrg[1] * btagWeight[0]"});
                //addVar({"eventWeight__mutrgdown",  "eventWeight_genputau * muonWeightId[0] * muonWeightIso[0] * muonWeightTrg[2] * btagWeight[0]"});

                // Muon SF stat / syst separated variations (POG recommendation)
                addVar({"eventWeight__muid_statup",     "eventWeight_genputau * muonWeightId[3] * muonWeightIso[0] * muonWeightTrg[0] * btagWeight[0]"});
                addVar({"eventWeight__muid_statdown",   "eventWeight_genputau * muonWeightId[4] * muonWeightIso[0] * muonWeightTrg[0] * btagWeight[0]"});
                addVar({"eventWeight__muid_systup",     "eventWeight_genputau * muonWeightId[5] * muonWeightIso[0] * muonWeightTrg[0] * btagWeight[0]"});
                addVar({"eventWeight__muid_systdown",   "eventWeight_genputau * muonWeightId[6] * muonWeightIso[0] * muonWeightTrg[0] * btagWeight[0]"});

                addVar({"eventWeight__muiso_statup",    "eventWeight_genputau * muonWeightId[0] * muonWeightIso[3] * muonWeightTrg[0] * btagWeight[0]"});
                addVar({"eventWeight__muiso_statdown",  "eventWeight_genputau * muonWeightId[0] * muonWeightIso[4] * muonWeightTrg[0] * btagWeight[0]"});
                addVar({"eventWeight__muiso_systup",    "eventWeight_genputau * muonWeightId[0] * muonWeightIso[5] * muonWeightTrg[0] * btagWeight[0]"});
                addVar({"eventWeight__muiso_systdown",  "eventWeight_genputau * muonWeightId[0] * muonWeightIso[6] * muonWeightTrg[0] * btagWeight[0]"});

                addVar({"eventWeight__mutrg_statup",    "eventWeight_genputau * muonWeightId[0] * muonWeightIso[0] * muonWeightTrg[3] * btagWeight[0]"});
                addVar({"eventWeight__mutrg_statdown",  "eventWeight_genputau * muonWeightId[0] * muonWeightIso[0] * muonWeightTrg[4] * btagWeight[0]"});
                addVar({"eventWeight__mutrg_systup",    "eventWeight_genputau * muonWeightId[0] * muonWeightIso[0] * muonWeightTrg[5] * btagWeight[0]"});
                addVar({"eventWeight__mutrg_systdown",  "eventWeight_genputau * muonWeightId[0] * muonWeightIso[0] * muonWeightTrg[6] * btagWeight[0]"});
            } else {
                // Electron SF variations — electron channel
                //addVar({"eventWeight__elecrecoup",    "eventWeight_genputau * elecWeightReco[1] * elecWeightId[0] * elecWeightTrg[0] * btagWeight[0]"});
                //addVar({"eventWeight__elecrecodown",  "eventWeight_genputau * elecWeightReco[2] * elecWeightId[0] * elecWeightTrg[0] * btagWeight[0]"});
                //addVar({"eventWeight__elecidup",      "eventWeight_genputau * elecWeightReco[0] * elecWeightId[1] * elecWeightTrg[0] * btagWeight[0]"});
                //addVar({"eventWeight__eleciddown",    "eventWeight_genputau * elecWeightReco[0] * elecWeightId[2] * elecWeightTrg[0] * btagWeight[0]"});
                addVar({"eventWeight__electrgup",     "eventWeight_genputau * elecWeightReco[0] * elecWeightId[0] * elecWeightTrg[1] * btagWeight[0]"});
                addVar({"eventWeight__electrgdown",   "eventWeight_genputau * elecWeightReco[0] * elecWeightId[0] * elecWeightTrg[2] * btagWeight[0]"});

                // Electron SF stat / syst separated variations (POG recommendation)
                addVar({"eventWeight__elecid_statup",     "eventWeight_genputau * elecWeightReco[0] * elecWeightId[3] * elecWeightTrg[0] * btagWeight[0]"});
                addVar({"eventWeight__elecid_statdown",   "eventWeight_genputau * elecWeightReco[0] * elecWeightId[4] * elecWeightTrg[0] * btagWeight[0]"});
                addVar({"eventWeight__elecid_systup",     "eventWeight_genputau * elecWeightReco[0] * elecWeightId[5] * elecWeightTrg[0] * btagWeight[0]"});
                addVar({"eventWeight__elecid_systdown",   "eventWeight_genputau * elecWeightReco[0] * elecWeightId[6] * elecWeightTrg[0] * btagWeight[0]"});

                addVar({"eventWeight__elecreco_statup",   "eventWeight_genputau * elecWeightReco[3] * elecWeightId[0] * elecWeightTrg[0] * btagWeight[0]"});
                addVar({"eventWeight__elecreco_statdown", "eventWeight_genputau * elecWeightReco[4] * elecWeightId[0] * elecWeightTrg[0] * btagWeight[0]"});
                addVar({"eventWeight__elecreco_systup",   "eventWeight_genputau * elecWeightReco[5] * elecWeightId[0] * elecWeightTrg[0] * btagWeight[0]"});
                addVar({"eventWeight__elecreco_systdown", "eventWeight_genputau * elecWeightReco[6] * elecWeightId[0] * elecWeightTrg[0] * btagWeight[0]"});
            }
            // muonHighPtAddUncUp/Dn removed: no official Run3 high-pT muon additional uncertainty prescription.

            // [TAU-01] Inclusive tauidjet (= quadrature sum of the decomposed sub-sources in 2022/2023, native POG total in 2024)
            // is NOT booked: using it together with the decomposed sub-sources double-counts the VSjet ID uncertainty.
            //addVar({"eventWeight__tauidjetup", "eventWeight_notau * tauWeightIdVsJet[0][1] * tauWeightIdVsEl[0][0] * tauWeightIdVsMu[0][0]"});
            //addVar({"eventWeight__tauidjetdown", "eventWeight_notau * tauWeightIdVsJet[0][2] * tauWeightIdVsEl[0][0] * tauWeightIdVsMu[0][0]"});
            // [TAU-01/02] Stat1dm{0,1,10,11}: 2022/2023 = POG stat1 eigenvector per DM;
            //             2024 = POG DM-binned total up/down (option A-1, see impl_Selection.cpp tauSFIdVsJet).
            addVar({"eventWeight__tauidjetStat1dm0"+tauYear+"up", "eventWeight_notau * tauWeightIdVsJet[0][3] * tauWeightIdVsEl[0][0] * tauWeightIdVsMu[0][0]"});
            addVar({"eventWeight__tauidjetStat1dm0"+tauYear+"down", "eventWeight_notau * tauWeightIdVsJet[0][4] * tauWeightIdVsEl[0][0] * tauWeightIdVsMu[0][0]"});
            addVar({"eventWeight__tauidjetStat1dm1"+tauYear+"up", "eventWeight_notau * tauWeightIdVsJet[0][5] * tauWeightIdVsEl[0][0] * tauWeightIdVsMu[0][0]"});
            addVar({"eventWeight__tauidjetStat1dm1"+tauYear+"down", "eventWeight_notau * tauWeightIdVsJet[0][6] * tauWeightIdVsEl[0][0] * tauWeightIdVsMu[0][0]"});
            addVar({"eventWeight__tauidjetStat1dm10"+tauYear+"up", "eventWeight_notau * tauWeightIdVsJet[0][7] * tauWeightIdVsEl[0][0] * tauWeightIdVsMu[0][0]"});
            addVar({"eventWeight__tauidjetStat1dm10"+tauYear+"down", "eventWeight_notau * tauWeightIdVsJet[0][8] * tauWeightIdVsEl[0][0] * tauWeightIdVsMu[0][0]"});
            addVar({"eventWeight__tauidjetStat1dm11"+tauYear+"up", "eventWeight_notau * tauWeightIdVsJet[0][9] * tauWeightIdVsEl[0][0] * tauWeightIdVsMu[0][0]"});
            addVar({"eventWeight__tauidjetStat1dm11"+tauYear+"down", "eventWeight_notau * tauWeightIdVsJet[0][10] * tauWeightIdVsEl[0][0] * tauWeightIdVsMu[0][0]"});
            // [TAU-02] The remaining decomposed sub-sources exist only in the 2022/2023 tau POG JSONs.
            // 2024_Summer24 (flag="dm") provides only nom/up/down, so these slots equal nominal (0% variation) and are not booked.
            if (tauYear != "2024") {
            addVar({"eventWeight__tauidjetStat2dm0"+tauYear+"up", "eventWeight_notau * tauWeightIdVsJet[0][11] * tauWeightIdVsEl[0][0] * tauWeightIdVsMu[0][0]"});
            addVar({"eventWeight__tauidjetStat2dm0"+tauYear+"down", "eventWeight_notau * tauWeightIdVsJet[0][12] * tauWeightIdVsEl[0][0] * tauWeightIdVsMu[0][0]"});
            addVar({"eventWeight__tauidjetStat2dm1"+tauYear+"up", "eventWeight_notau * tauWeightIdVsJet[0][13] * tauWeightIdVsEl[0][0] * tauWeightIdVsMu[0][0]"});
            addVar({"eventWeight__tauidjetStat2dm1"+tauYear+"down", "eventWeight_notau * tauWeightIdVsJet[0][14] * tauWeightIdVsEl[0][0] * tauWeightIdVsMu[0][0]"});
            addVar({"eventWeight__tauidjetStat2dm10"+tauYear+"up", "eventWeight_notau * tauWeightIdVsJet[0][15] * tauWeightIdVsEl[0][0] * tauWeightIdVsMu[0][0]"});
            addVar({"eventWeight__tauidjetStat2dm10"+tauYear+"down", "eventWeight_notau * tauWeightIdVsJet[0][16] * tauWeightIdVsEl[0][0] * tauWeightIdVsMu[0][0]"});
            addVar({"eventWeight__tauidjetStat2dm11"+tauYear+"up", "eventWeight_notau * tauWeightIdVsJet[0][17] * tauWeightIdVsEl[0][0] * tauWeightIdVsMu[0][0]"});
            addVar({"eventWeight__tauidjetStat2dm11"+tauYear+"down", "eventWeight_notau * tauWeightIdVsJet[0][18] * tauWeightIdVsEl[0][0] * tauWeightIdVsMu[0][0]"});
            addVar({"eventWeight__tauidjetSystallerasup", "eventWeight_notau * tauWeightIdVsJet[0][19] * tauWeightIdVsEl[0][0] * tauWeightIdVsMu[0][0]"});
            addVar({"eventWeight__tauidjetSystallerasdown", "eventWeight_notau * tauWeightIdVsJet[0][20] * tauWeightIdVsEl[0][0] * tauWeightIdVsMu[0][0]"});
            addVar({"eventWeight__tauidjetSyst"+tauYear+"up", "eventWeight_notau * tauWeightIdVsJet[0][21] * tauWeightIdVsEl[0][0] * tauWeightIdVsMu[0][0]"});
            addVar({"eventWeight__tauidjetSyst"+tauYear+"down", "eventWeight_notau * tauWeightIdVsJet[0][22] * tauWeightIdVsEl[0][0] * tauWeightIdVsMu[0][0]"});
            addVar({"eventWeight__tauidjetSystTESdm0"+tauYear+"up", "eventWeight_notau * tauWeightIdVsJet[0][23] * tauWeightIdVsEl[0][0] * tauWeightIdVsMu[0][0]"});
            addVar({"eventWeight__tauidjetSystTESdm0"+tauYear+"down", "eventWeight_notau * tauWeightIdVsJet[0][24] * tauWeightIdVsEl[0][0] * tauWeightIdVsMu[0][0]"});
            addVar({"eventWeight__tauidjetSystTESdm1"+tauYear+"up", "eventWeight_notau * tauWeightIdVsJet[0][25] * tauWeightIdVsEl[0][0] * tauWeightIdVsMu[0][0]"});
            addVar({"eventWeight__tauidjetSystTESdm1"+tauYear+"down", "eventWeight_notau * tauWeightIdVsJet[0][26] * tauWeightIdVsEl[0][0] * tauWeightIdVsMu[0][0]"});
            addVar({"eventWeight__tauidjetSystTESdm10"+tauYear+"up", "eventWeight_notau * tauWeightIdVsJet[0][27] * tauWeightIdVsEl[0][0] * tauWeightIdVsMu[0][0]"});
            addVar({"eventWeight__tauidjetSystTESdm10"+tauYear+"down", "eventWeight_notau * tauWeightIdVsJet[0][28] * tauWeightIdVsEl[0][0] * tauWeightIdVsMu[0][0]"});
            addVar({"eventWeight__tauidjetSystTESdm11"+tauYear+"up", "eventWeight_notau * tauWeightIdVsJet[0][29] * tauWeightIdVsEl[0][0] * tauWeightIdVsMu[0][0]"});
            addVar({"eventWeight__tauidjetSystTESdm11"+tauYear+"down", "eventWeight_notau * tauWeightIdVsJet[0][30] * tauWeightIdVsEl[0][0] * tauWeightIdVsMu[0][0]"});
            } // end 2022/2023-only decomposed sub-sources
            // [TAU-01] High-pT sub-sources (indices 31..38) are not booked: the analysis evaluates flag="dm" only,
            // and in all 5 bundled tau POG JSONs these keys equal the nominal SF (0% variation).
            //addVar({"eventWeight__tauidjetHighptstat_bin1up", "eventWeight_notau * tauWeightIdVsJet[0][31] * tauWeightIdVsEl[0][0] * tauWeightIdVsMu[0][0]"});
            //addVar({"eventWeight__tauidjetHighptstat_bin1down", "eventWeight_notau * tauWeightIdVsJet[0][32] * tauWeightIdVsEl[0][0] * tauWeightIdVsMu[0][0]"});
            //addVar({"eventWeight__tauidjetHighptstat_bin2up", "eventWeight_notau * tauWeightIdVsJet[0][33] * tauWeightIdVsEl[0][0] * tauWeightIdVsMu[0][0]"});
            //addVar({"eventWeight__tauidjetHighptstat_bin2down", "eventWeight_notau * tauWeightIdVsJet[0][34] * tauWeightIdVsEl[0][0] * tauWeightIdVsMu[0][0]"});
            //addVar({"eventWeight__tauidjetHighptsystup", "eventWeight_notau * tauWeightIdVsJet[0][35] * tauWeightIdVsEl[0][0] * tauWeightIdVsMu[0][0]"});
            //addVar({"eventWeight__tauidjetHighptsystdown", "eventWeight_notau * tauWeightIdVsJet[0][36] * tauWeightIdVsEl[0][0] * tauWeightIdVsMu[0][0]"});
            //addVar({"eventWeight__tauidjetHighptextrapup", "eventWeight_notau * tauWeightIdVsJet[0][37] * tauWeightIdVsEl[0][0] * tauWeightIdVsMu[0][0]"});
            //addVar({"eventWeight__tauidjetHighptextrapdown", "eventWeight_notau * tauWeightIdVsJet[0][38] * tauWeightIdVsEl[0][0] * tauWeightIdVsMu[0][0]"});
            // [TAU-01] Legacy aliases removed: they are exact copies of Stat1dm* and were double/quadruple-counted downstream.
            //addVar({"eventWeight__tauidjetUncert0up", "eventWeight__tauidjetStat1dm0"+tauYear+"up"});
            //addVar({"eventWeight__tauidjetUncert0down", "eventWeight__tauidjetStat1dm0"+tauYear+"down"});
            //addVar({"eventWeight__tauidjetUncert1up", "eventWeight__tauidjetStat1dm1"+tauYear+"up"});
            //addVar({"eventWeight__tauidjetUncert1down", "eventWeight__tauidjetStat1dm1"+tauYear+"down"});
            //addVar({"eventWeight__tauidjetSystdm0"+tauYear+"up", "eventWeight__tauidjetStat1dm0"+tauYear+"up"});
            //addVar({"eventWeight__tauidjetSystdm0"+tauYear+"down", "eventWeight__tauidjetStat1dm0"+tauYear+"down"});
            //addVar({"eventWeight__tauidjetSystdm1"+tauYear+"up", "eventWeight__tauidjetStat1dm1"+tauYear+"up"});
            //addVar({"eventWeight__tauidjetSystdm1"+tauYear+"down", "eventWeight__tauidjetStat1dm1"+tauYear+"down"});
            //addVar({"eventWeight__tauidjetSystdm10"+tauYear+"up", "eventWeight__tauidjetStat1dm10"+tauYear+"up"});
            //addVar({"eventWeight__tauidjetSystdm10"+tauYear+"down", "eventWeight__tauidjetStat1dm10"+tauYear+"down"});
            //addVar({"eventWeight__tauidjetSystdm11"+tauYear+"up", "eventWeight__tauidjetStat1dm11"+tauYear+"up"});
            //addVar({"eventWeight__tauidjetSystdm11"+tauYear+"down", "eventWeight__tauidjetStat1dm11"+tauYear+"down"});
            addVar({"eventWeight__tauidelup", "eventWeight_notau * tauWeightIdVsJet[0][0] * tauWeightIdVsEl[0][1] * tauWeightIdVsMu[0][0]"});
            addVar({"eventWeight__tauideldown", "eventWeight_notau * tauWeightIdVsJet[0][0] * tauWeightIdVsEl[0][2] * tauWeightIdVsMu[0][0]"});
            addVar({"eventWeight__tauidmuup", "eventWeight_notau * tauWeightIdVsJet[0][0] * tauWeightIdVsEl[0][0] * tauWeightIdVsMu[0][1]"});
            addVar({"eventWeight__tauidmudown", "eventWeight_notau * tauWeightIdVsJet[0][0] * tauWeightIdVsEl[0][0] * tauWeightIdVsMu[0][2]"});
            // Fixed-WP btag systematics (BTV POG Wiki convention: btagSFbc_correlated, btagSFbc_<era>, btagSFlight_correlated, btagSFlight_<era>)
            // btagWeight indices: 0=central, 1/2=combined corr up/dn, 3/4=combined uncorr up/dn,
            //                     5/6=btagSFbc_correlated up/dn, 7/8=btagSFbc_<era> up/dn,
            //                     9/10=btagSFlight_correlated up/dn, 11/12=btagSFlight_<era> up/dn
            std::string btagSystEra = "2022";
            if (_isRun22) btagSystEra = "2022";
            else if (_isRun22EE) btagSystEra = "2022EE";
            else if (_isRun23) btagSystEra = "2023";
            else if (_isRun23BPix) btagSystEra = "2023BPix";
            else if (_isRun24) btagSystEra = "2024";
            //addVar({"eventWeight__btagcorrup",     "eventWeight_nobtag * btagWeight[1]"});
            //addVar({"eventWeight__btagcorrdown",   "eventWeight_nobtag * btagWeight[2]"});
            //addVar({"eventWeight__btaguncorrup",   "eventWeight_nobtag * btagWeight[3]"});
            //addVar({"eventWeight__btaguncorrdown", "eventWeight_nobtag * btagWeight[4]"});
            addVar({"eventWeight__btagSFbc_correlatedup",            "eventWeight_nobtag * btagWeight[5]"});
            addVar({"eventWeight__btagSFbc_correlateddown",          "eventWeight_nobtag * btagWeight[6]"});
            addVar({"eventWeight__btagSFbc_" + btagSystEra + "up",   "eventWeight_nobtag * btagWeight[7]"});
            addVar({"eventWeight__btagSFbc_" + btagSystEra + "down", "eventWeight_nobtag * btagWeight[8]"});
            addVar({"eventWeight__btagSFlight_correlatedup",            "eventWeight_nobtag * btagWeight[9]"});
            addVar({"eventWeight__btagSFlight_correlateddown",          "eventWeight_nobtag * btagWeight[10]"});
            addVar({"eventWeight__btagSFlight_" + btagSystEra + "up",   "eventWeight_nobtag * btagWeight[11]"});
            addVar({"eventWeight__btagSFlight_" + btagSystEra + "down", "eventWeight_nobtag * btagWeight[12]"});

            if (_applytauFF) {
                addVar({"eventWeight__tauFFstatup", "eventWeight * tauFFstatup"});
                addVar({"eventWeight__tauFFstatdown", "eventWeight * tauFFstatdown"});
                addVar({"eventWeight__tauFFsystup", "eventWeight * tauFFsystup"});
                addVar({"eventWeight__tauFFsystdown", "eventWeight * tauFFsystdown"});
            }

            // no tau - nominal is eventWeight_notau
            addVar({"eventWeight_notau_nopu", "unitGenWeight * TopPtWeight[0] * eventWeight_lep * btagWeight[0]"});
            addVar({"eventWeight_notau__puup", "unitGenWeight * TopPtWeight[0] * puWeight[1] * eventWeight_lep * btagWeight[0]"});
            addVar({"eventWeight_notau__pudown", "unitGenWeight * TopPtWeight[0] * puWeight[2] * eventWeight_lep * btagWeight[0]"});
            addVar({"eventWeight_notau__topptup", "unitGenWeight * TopPtWeight[1] * puWeight[0] * eventWeight_lep * btagWeight[0]"});
            addVar({"eventWeight_notau__topptdown", "unitGenWeight * TopPtWeight[2] * puWeight[0] * eventWeight_lep * btagWeight[0]"});

            // Lepton SF variations (no-tau denominator) — channel-dependent
            if (_isMuonCh) {
                //addVar({"eventWeight_notau__muidup",    "eventWeight_genpu * muonWeightId[1] * muonWeightIso[0] * muonWeightTrg[0] * btagWeight[0]"});
                //addVar({"eventWeight_notau__muiddown",  "eventWeight_genpu * muonWeightId[2] * muonWeightIso[0] * muonWeightTrg[0] * btagWeight[0]"});
                //addVar({"eventWeight_notau__muisoup",   "eventWeight_genpu * muonWeightId[0] * muonWeightIso[1] * muonWeightTrg[0] * btagWeight[0]"});
                //addVar({"eventWeight_notau__muisodown", "eventWeight_genpu * muonWeightId[0] * muonWeightIso[2] * muonWeightTrg[0] * btagWeight[0]"});
                //addVar({"eventWeight_notau__mutrgup",   "eventWeight_genpu * muonWeightId[0] * muonWeightIso[0] * muonWeightTrg[1] * btagWeight[0]"});
                //addVar({"eventWeight_notau__mutrgdown", "eventWeight_genpu * muonWeightId[0] * muonWeightIso[0] * muonWeightTrg[2] * btagWeight[0]"});

                // Muon SF stat / syst separated variations (POG recommendation)
                addVar({"eventWeight_notau__muid_statup",    "eventWeight_genpu * muonWeightId[3] * muonWeightIso[0] * muonWeightTrg[0] * btagWeight[0]"});
                addVar({"eventWeight_notau__muid_statdown",  "eventWeight_genpu * muonWeightId[4] * muonWeightIso[0] * muonWeightTrg[0] * btagWeight[0]"});
                addVar({"eventWeight_notau__muid_systup",    "eventWeight_genpu * muonWeightId[5] * muonWeightIso[0] * muonWeightTrg[0] * btagWeight[0]"});
                addVar({"eventWeight_notau__muid_systdown",  "eventWeight_genpu * muonWeightId[6] * muonWeightIso[0] * muonWeightTrg[0] * btagWeight[0]"});

                addVar({"eventWeight_notau__muiso_statup",   "eventWeight_genpu * muonWeightId[0] * muonWeightIso[3] * muonWeightTrg[0] * btagWeight[0]"});
                addVar({"eventWeight_notau__muiso_statdown", "eventWeight_genpu * muonWeightId[0] * muonWeightIso[4] * muonWeightTrg[0] * btagWeight[0]"});
                addVar({"eventWeight_notau__muiso_systup",   "eventWeight_genpu * muonWeightId[0] * muonWeightIso[5] * muonWeightTrg[0] * btagWeight[0]"});
                addVar({"eventWeight_notau__muiso_systdown", "eventWeight_genpu * muonWeightId[0] * muonWeightIso[6] * muonWeightTrg[0] * btagWeight[0]"});

                addVar({"eventWeight_notau__mutrg_statup",   "eventWeight_genpu * muonWeightId[0] * muonWeightIso[0] * muonWeightTrg[3] * btagWeight[0]"});
                addVar({"eventWeight_notau__mutrg_statdown", "eventWeight_genpu * muonWeightId[0] * muonWeightIso[0] * muonWeightTrg[4] * btagWeight[0]"});
                addVar({"eventWeight_notau__mutrg_systup",   "eventWeight_genpu * muonWeightId[0] * muonWeightIso[0] * muonWeightTrg[5] * btagWeight[0]"});
                addVar({"eventWeight_notau__mutrg_systdown", "eventWeight_genpu * muonWeightId[0] * muonWeightIso[0] * muonWeightTrg[6] * btagWeight[0]"});
            } else {
                //addVar({"eventWeight_notau__elecrecoup",   "eventWeight_genpu * elecWeightReco[1] * elecWeightId[0] * elecWeightTrg[0] * btagWeight[0]"});
                //addVar({"eventWeight_notau__elecrecodown", "eventWeight_genpu * elecWeightReco[2] * elecWeightId[0] * elecWeightTrg[0] * btagWeight[0]"});
                //addVar({"eventWeight_notau__elecidup",     "eventWeight_genpu * elecWeightReco[0] * elecWeightId[1] * elecWeightTrg[0] * btagWeight[0]"});
                //addVar({"eventWeight_notau__eleciddown",   "eventWeight_genpu * elecWeightReco[0] * elecWeightId[2] * elecWeightTrg[0] * btagWeight[0]"});
                addVar({"eventWeight_notau__electrgup",    "eventWeight_genpu * elecWeightReco[0] * elecWeightId[0] * elecWeightTrg[1] * btagWeight[0]"});
                addVar({"eventWeight_notau__electrgdown",  "eventWeight_genpu * elecWeightReco[0] * elecWeightId[0] * elecWeightTrg[2] * btagWeight[0]"});

                // Electron SF stat / syst separated variations (no-tau variant)
                addVar({"eventWeight_notau__elecid_statup",     "eventWeight_genpu * elecWeightReco[0] * elecWeightId[3] * elecWeightTrg[0] * btagWeight[0]"});
                addVar({"eventWeight_notau__elecid_statdown",   "eventWeight_genpu * elecWeightReco[0] * elecWeightId[4] * elecWeightTrg[0] * btagWeight[0]"});
                addVar({"eventWeight_notau__elecid_systup",     "eventWeight_genpu * elecWeightReco[0] * elecWeightId[5] * elecWeightTrg[0] * btagWeight[0]"});
                addVar({"eventWeight_notau__elecid_systdown",   "eventWeight_genpu * elecWeightReco[0] * elecWeightId[6] * elecWeightTrg[0] * btagWeight[0]"});

                addVar({"eventWeight_notau__elecreco_statup",   "eventWeight_genpu * elecWeightReco[3] * elecWeightId[0] * elecWeightTrg[0] * btagWeight[0]"});
                addVar({"eventWeight_notau__elecreco_statdown", "eventWeight_genpu * elecWeightReco[4] * elecWeightId[0] * elecWeightTrg[0] * btagWeight[0]"});
                addVar({"eventWeight_notau__elecreco_systup",   "eventWeight_genpu * elecWeightReco[5] * elecWeightId[0] * elecWeightTrg[0] * btagWeight[0]"});
                addVar({"eventWeight_notau__elecreco_systdown", "eventWeight_genpu * elecWeightReco[6] * elecWeightId[0] * elecWeightTrg[0] * btagWeight[0]"});
            }
            // muonHighPtAddUncUp/Dn removed: no official Run3 high-pT muon additional uncertainty prescription.

            // Fixed-WP btag systematics (no-tau variant)
            //addVar({"eventWeight_notau__btagcorrup",     "eventWeight_genpumu * btagWeight[1]"});
            //addVar({"eventWeight_notau__btagcorrdown",   "eventWeight_genpumu * btagWeight[2]"});
            //addVar({"eventWeight_notau__btaguncorrup",   "eventWeight_genpumu * btagWeight[3]"});
            //addVar({"eventWeight_notau__btaguncorrdown", "eventWeight_genpumu * btagWeight[4]"});
            addVar({"eventWeight_notau__btagSFbc_correlatedup",            "eventWeight_genpumu * btagWeight[5]"});
            addVar({"eventWeight_notau__btagSFbc_correlateddown",          "eventWeight_genpumu * btagWeight[6]"});
            addVar({"eventWeight_notau__btagSFbc_" + btagSystEra + "up",   "eventWeight_genpumu * btagWeight[7]"});
            addVar({"eventWeight_notau__btagSFbc_" + btagSystEra + "down", "eventWeight_genpumu * btagWeight[8]"});
            addVar({"eventWeight_notau__btagSFlight_correlatedup",            "eventWeight_genpumu * btagWeight[9]"});
            addVar({"eventWeight_notau__btagSFlight_correlateddown",          "eventWeight_genpumu * btagWeight[10]"});
            addVar({"eventWeight_notau__btagSFlight_" + btagSystEra + "up",   "eventWeight_genpumu * btagWeight[11]"});
            addVar({"eventWeight_notau__btagSFlight_" + btagSystEra + "down", "eventWeight_genpumu * btagWeight[12]"});


            if (_syst == "theory") {
                // ME: [0] is renscfact=0.5d0 facscfact=0.5d0 ; [1] is renscfact=0.5d0 facscfact=1d0 ; [3] is renscfact=1d0 facscfact=0.5d0 ;
                //     [5] is renscfact=1d0 facscfact=2d0 ; [7] is renscfact=2d0 facscfact=1d0 ; [8] is renscfact=2d0 facscfact=2d0
                addVar({"eventWeight__mescaledown", "eventWeight * LHEScaleWeight[0]"});
                addVar({"eventWeight__renscaledown", "eventWeight * LHEScaleWeight[1]"});
                addVar({"eventWeight__facscaledown", "eventWeight * LHEScaleWeight[3]"});
                addVar({"eventWeight__facscaleup",   "eventWeight * LHEScaleWeight[5]"});
                addVar({"eventWeight__renscaleup",   "eventWeight * LHEScaleWeight[7]"});
                addVar({"eventWeight__mescaleup",     "eventWeight * LHEScaleWeight[8]"});
                // notau
                addVar({"eventWeight_notau__mescaledown", "eventWeight_notau * LHEScaleWeight[0]"});
                addVar({"eventWeight_notau__renscaledown", "eventWeight_notau * LHEScaleWeight[1]"});
                addVar({"eventWeight_notau__facscaledown", "eventWeight_notau * LHEScaleWeight[3]"});
                addVar({"eventWeight_notau__facscaleup",   "eventWeight_notau * LHEScaleWeight[5]"});
                addVar({"eventWeight_notau__renscaleup",   "eventWeight_notau * LHEScaleWeight[7]"});
                addVar({"eventWeight_notau__mescaleup",     "eventWeight_notau * LHEScaleWeight[8]"});
                // PS: [0] is ISR=2 FSR=1; [1] is ISR=1 FSR=2; [2] is ISR=0.5 FSR=1; [3] is ISR=1 FSR=0.5;
                addVar({"eventWeight__isrup",   "eventWeight * PSWeight[0]"});
                addVar({"eventWeight__fsrup",   "eventWeight * PSWeight[1]"});
                addVar({"eventWeight__isrdown", "eventWeight * PSWeight[2]"});
                addVar({"eventWeight__fsrdown", "eventWeight * PSWeight[3]"});
                // notau
                addVar({"eventWeight_notau__isrup",   "eventWeight_notau * PSWeight[0]"});
                addVar({"eventWeight_notau__fsrup",   "eventWeight_notau * PSWeight[1]"});
                addVar({"eventWeight_notau__isrdown", "eventWeight_notau * PSWeight[2]"});
                addVar({"eventWeight_notau__fsrdown", "eventWeight_notau * PSWeight[3]"});
                // PDF: LHA IDs 306000 - 306102. 306000 = nominal.
                for (int i=1; i<=102; i++) {
                    addVar({"eventWeight__pdf" + std::to_string(i), "eventWeight * LHEPdfWeight[" + std::to_string(i) + "]"});
                    addVar({"eventWeight_notau__pdf" + std::to_string(i), "eventWeight_notau * LHEPdfWeight[" + std::to_string(i) + "]"});
                }
                addVar({"eventWeight__pdfalphasup",     "eventWeight * LHEPdfWeight[102]"});
                addVar({"eventWeight__pdfalphasdown",   "eventWeight * LHEPdfWeight[101]"});
                addVar({"eventWeight_notau__pdfalphasup",   "eventWeight_notau * LHEPdfWeight[102]"});
                addVar({"eventWeight_notau__pdfalphasdown", "eventWeight_notau * LHEPdfWeight[101]"});
            }
        }
    }
    
}

void TopLFVAnalyzer::storeOutputBranches() {
    // define variables that you want to store
    addVartoStore("run");
    addVartoStore("event");
    addVartoStore("luminosityBlock");
    addVartoStore("eventWeight.*");
    addVartoStore("nmuonpass");
    addVartoStore("nelepass");
    addVartoStore("ncleanjetspass");
    addVartoStore("ncleanbjetspass");
    addVartoStore("ncleantaupass");
    addVartoStore("Jet_pt");
    addVartoStore("Jet1_.*");
    addVartoStore("Jet2_.*");
    addVartoStore("Jet3_.*");
    addVartoStore("bJet1_.*");
    addVartoStore("Tau1.*");
    if (_isMuonCh) {
        addVartoStore("Muon1.*");
    } else {
        addVartoStore("Electron1.*");
    }
    addVartoStore("Lep1_phi");
    addVartoStore("Tau1_phi");   // already covered by Tau1.*, but explicit is clear
    addVartoStore("leptau.*");
    //addVartoStore("MET_pt");
    //addVartoStore("MET_phi");
    addVartoStore("PuppiMET_pt");
    addVartoStore("PuppiMET_phi");
    addVartoStore("chi2.*");
    addVartoStore("btag.*");
    addVartoStore("Jet_HT");           // scalar HT of all selected jets
    addVartoStore("lepMET_dPhi");     // DNN: |Δφ(lep, MET)|
    addVartoStore("tauMET_dPhi");     // DNN: |Δφ(τ, MET)|
    addVartoStore("lepbjet_dR");      // DNN: ΔR(lep, b-jet)
    addVartoStore("taubjet_dR");      // DNN: ΔR(τ, b-jet)
    addVartoStore("leptaubjet1_mass");// DNN: m(lep+τ+b)
    addVartoStore("st_met");
    addVartoStore("GenPart_top_pt");
    addVartoStore("TopPtWeight");
    addVartoStore("LHEPart_pt");
    addVartoStore("LHEPart_pdgId");
    addVartoStore("tauWeight.*");
    addVartoStore("tauFF.*");
    addVartoStore("isFakeTau");
}

void TopLFVAnalyzer::bookHists() {
    std::string lep = "e", title_tmp = "";
    if (_isMuonCh) lep = "#mu"; 
    std::vector<std::string> init_weight = {""};
    std::string btagSystEra = "2022";
    if (_isRun22) btagSystEra = "2022";
    else if (_isRun22EE) btagSystEra = "2022EE";
    else if (_isRun23) btagSystEra = "2023";
    else if (_isRun23BPix) btagSystEra = "2023BPix";
    else if (_isRun24) btagSystEra = "2024";
    // Base weight suffixes common to both channels
    std::vector<std::string> sf_weight = {
        "",
        "_nobtag", "_nopu", "_notau", "_notoppt",
        "__puup",   "__pudown",
        "__topptup", "__topptdown",
        // Fixed-WP btag variations (BTV POG Wiki convention: btagSFbc_correlated, btagSFbc_<era>, btagSFlight_correlated, btagSFlight_<era>)
        //"__btagcorrup",     "__btagcorrdown",
        //"__btaguncorrup",   "__btaguncorrdown",
        "__btagSFbc_correlatedup",            "__btagSFbc_correlateddown",
        "__btagSFbc_" + btagSystEra + "up",   "__btagSFbc_" + btagSystEra + "down",
        "__btagSFlight_correlatedup",            "__btagSFlight_correlateddown",
        "__btagSFlight_" + btagSystEra + "up",   "__btagSFlight_" + btagSystEra + "down",
    };
    // Channel-dependent lepton SF suffixes
    if (_isMuonCh) {
        sf_weight.insert(sf_weight.end(), {
            //"__muidup",   "__muiddown",
            //"__muisoup",  "__muisodown",
            //"__mutrgup",  "__mutrgdown",
            "__muid_statup",   "__muid_statdown",
            "__muid_systup",   "__muid_systdown",
            "__muiso_statup",  "__muiso_statdown",
            "__muiso_systup",  "__muiso_systdown",
            "__mutrg_statup",  "__mutrg_statdown",
            "__mutrg_systup",  "__mutrg_systdown",
            // Note: __muhighptup/down removed — no official Run3 high-pT muon prescription
        });
    } else {
        sf_weight.insert(sf_weight.end(), {
            //"__elecrecoup",  "__elecrecodown",
            //"__elecidup",    "__eleciddown",
            "__electrgup",   "__electrgdown",
            "__elecid_statup",     "__elecid_statdown",
            "__elecid_systup",     "__elecid_systdown",
            "__elecreco_statup",   "__elecreco_statdown",
            "__elecreco_systup",   "__elecreco_systdown",
        });
    }



    // [TAU-01] Inclusive tauidjet, legacy aliases (Uncert0/1, Systdm*) and 0%-variation high-pT sources removed.
    std::vector<std::string> sf_weight_tau = {//"__tauidjetup", "__tauidjetdown",
                                              "__tauidjetStat1dm0"+tauYear+"up", "__tauidjetStat1dm0"+tauYear+"down",
                                              "__tauidjetStat1dm1"+tauYear+"up", "__tauidjetStat1dm1"+tauYear+"down",
                                              "__tauidjetStat1dm10"+tauYear+"up", "__tauidjetStat1dm10"+tauYear+"down",
                                              "__tauidjetStat1dm11"+tauYear+"up", "__tauidjetStat1dm11"+tauYear+"down",
                                              //"__tauidjetUncert0up", "__tauidjetUncert0down",
                                              //"__tauidjetUncert1up", "__tauidjetUncert1down",
                                              //"__tauidjetSystdm0"+tauYear+"up", "__tauidjetSystdm0"+tauYear+"down",
                                              //"__tauidjetSystdm1"+tauYear+"up", "__tauidjetSystdm1"+tauYear+"down",
                                              //"__tauidjetSystdm10"+tauYear+"up", "__tauidjetSystdm10"+tauYear+"down",
                                              //"__tauidjetSystdm11"+tauYear+"up", "__tauidjetSystdm11"+tauYear+"down",
                                              //"__tauidjetHighptstat_bin1up", "__tauidjetHighptstat_bin1down",
                                              //"__tauidjetHighptstat_bin2up", "__tauidjetHighptstat_bin2down",
                                              //"__tauidjetHighptsystup", "__tauidjetHighptsystdown",
                                              //"__tauidjetHighptextrapup", "__tauidjetHighptextrapdown",
                                              "__tauidelup", "__tauideldown", "__tauidmuup", "__tauidmudown"};
    // [TAU-02] 2022/2023-only decomposed sub-sources (not provided by the 2024_Summer24 tau POG JSON).
    if (tauYear != "2024") {
        std::vector<std::string> sf_weight_tau_decomp = {
                                              "__tauidjetStat2dm0"+tauYear+"up", "__tauidjetStat2dm0"+tauYear+"down",
                                              "__tauidjetStat2dm1"+tauYear+"up", "__tauidjetStat2dm1"+tauYear+"down",
                                              "__tauidjetStat2dm10"+tauYear+"up", "__tauidjetStat2dm10"+tauYear+"down",
                                              "__tauidjetStat2dm11"+tauYear+"up", "__tauidjetStat2dm11"+tauYear+"down",
                                              "__tauidjetSystallerasup", "__tauidjetSystallerasdown",
                                              "__tauidjetSyst"+tauYear+"up", "__tauidjetSyst"+tauYear+"down",
                                              "__tauidjetSystTESdm0"+tauYear+"up", "__tauidjetSystTESdm0"+tauYear+"down",
                                              "__tauidjetSystTESdm1"+tauYear+"up", "__tauidjetSystTESdm1"+tauYear+"down",
                                              "__tauidjetSystTESdm10"+tauYear+"up", "__tauidjetSystTESdm10"+tauYear+"down",
                                              "__tauidjetSystTESdm11"+tauYear+"up", "__tauidjetSystTESdm11"+tauYear+"down"};
        sf_weight_tau.insert(sf_weight_tau.end(), sf_weight_tau_decomp.begin(), sf_weight_tau_decomp.end());
    }

    std::vector<std::string> sf_weight_FF ={"__tauFFstatup", "__tauFFstatdown", "__tauFFsystup", "__tauFFsystdown"};

    std::vector<std::string> theory_weight = {"__isrup", "__fsrup", "__isrdown", "__fsrdown",
                   "__mescaleup", "__mescaledown", "__renscaleup", "__renscaledown", "__facscaleup", "__facscaledown",
                   "__pdfalphasup", "__pdfalphasdown"};
                   //Not including pdf eigenvectors for plots

    //Step definition. To replace for tauFF
    //This implies histos w/o FF must be drawn, for bSF and other weights renormalization
    std::string minstep_S1 = "0";
    std::string minstep_S2 = "00";
    std::string minstep_S3 = "000";
    std::string minstep_S4 = "0000";
    std::string minstep_S5 = "00000";

    if (_applytauFF) {
        minstep_S1 = "00000";
        minstep_S2 = "00000";
        //minstep_S3 = "00000";
        minstep_S4 = "00000";
        minstep_S5 = "00000";
    }

    // TODO refine this. Too heavy? we will see.
    std::vector<std::string> syst_weight;
    if (_syst == "" or _syst == "nosyst" or _syst == "data" or ext_syst) {
        syst_weight = init_weight;
        if (_syst != "data") {
            // S4/S5 diagnostic histograms w/o b-tag SF to check b-tag SF closure (S4) and net effect in SR (S5).
            // Method 1a (Fixed WP) does not use b-tag normalization; general _nobtag histograms are removed.
            add1DHist({"h_nevents", ";Number of events w/o b SF;Events", 2, -0.5, 1.5}, "one", "eventWeight", "_nobtag", minstep_S4, "");
        }
    }
    else {
        syst_weight = sf_weight;
        if (_syst == "theory") syst_weight.insert(syst_weight.end(), theory_weight.begin(), theory_weight.end());
    }

    // S1 w/o tau SF
    maxstep = "00"; //Must be +1 step than its cut
    for (std::string weightstr : syst_weight) {
        if (weightstr.find("notau") != std::string::npos) continue;
        if (weightstr.find("notoppt") != std::string::npos) continue;

        add1DHist({"h_nevents_notausf", ";Number of events;Events", 2, -0.5, 1.5}, "one", "eventWeight_notau", weightstr, minstep_S1, maxstep);
        add1DHist({"h_nvtx_notausf", ";Number of primary vertex;Events", 70, 0.0, 70.0}, "PV_npvsGood", "eventWeight_notau", weightstr, minstep_S1, maxstep);

        add1DHist({"h_puppimet_pt_notausf", ";PuppiMET (GeV);Events", 20, 0, 400}, "PuppiMET_pt", "eventWeight_notau", weightstr, minstep_S1, maxstep);
        add1DHist({"h_puppisum_et_notausf", ";Sum ET;Events", 50, 0.0, 5000.0}, "PuppiMET_sumEt", "eventWeight_notau", weightstr, minstep_S1, maxstep);
        add1DHist({"h_puppimet_phi_notausf", ";PuppiMET #phi;Events", 20, -3.2, 3.2}, "PuppiMET_phi", "eventWeight_notau", weightstr, minstep_S1, maxstep);

        add1DHist({"h_ncleantaupass_notausf", ";#tau_{h} multiplicity;Events", 5, 0.0, 5.0}, "ncleantaupass", "eventWeight_notau", weightstr, minstep_S1, maxstep);
        add1DHist({"h_ncleanjetspass_notausf", ";Jet multiplicity;Events", 10, 0.0, 10.0}, "ncleanjetspass", "eventWeight_notau", weightstr, minstep_S1, maxstep);
        add1DHist({"h_ncleanbjetspass_notausf", ";b-tagged jet multiplicity;Events", 5, 0.0, 5.0}, "ncleanbjetspass", "eventWeight_notau", weightstr, minstep_S1, maxstep);

        if (_isMuonCh) { 
            add1DHist({"h_nmuonpass_notausf", ";Muon multiplicity;Events", 5, 0.0, 5.0}, "nmuonpass", "eventWeight_notau", weightstr, minstep_S1, maxstep);
            add1DHist({"h_muon1_pt_notausf", ";Muon p_{T} (GeV);Events", 10, 0, 200}, "Muon1_pt", "eventWeight_notau", weightstr, minstep_S1, maxstep);
            add1DHist({"h_muon1_eta_notausf", ";Muon #eta;Events", 20, -2.4, 2.4}, "Muon1_eta", "eventWeight_notau", weightstr, minstep_S1, maxstep);
        } else {
            add1DHist({"h_nelepass_notausf", ";electron multiplicity;Events", 5, 0.0, 5.0}, "nelepass", "eventWeight_notau", weightstr, minstep_S1, maxstep);
            add1DHist({"h_electron1_pt_notausf", ";Electron p_{T} (GeV);Events", 10, 0, 200}, "Electron1_pt", "eventWeight_notau", weightstr, minstep_S1, maxstep);
            add1DHist({"h_electron1_eta_notausf", ";Electron #eta;Events", 20, -2.4, 2.4}, "Electron1_eta", "eventWeight_notau", weightstr, minstep_S1, maxstep);
        }
        title_tmp = std::string(";m_{T}(")+lep+", MET) (GeV);Events";
        add1DHist({"h_lepMET_mt_notausf", title_tmp.c_str(), 20, 0, 400}, "lepMET_mt", "eventWeight_notau", weightstr, minstep_S1, maxstep);

        add1DHist({"h_jet1_pt_notausf", ";Leading jet p_{T} (GeV);Events", 20, 0, 400}, "Jet1_pt", "eventWeight_notau", weightstr, minstep_S1, maxstep);
        add1DHist({"h_jet1_eta_notausf", ";Leading jet #eta;Events", 20, -2.4, 2.4}, "Jet1_eta", "eventWeight_notau", weightstr, minstep_S1, maxstep);
        add1DHist({"h_jet1_mass_notausf", ";Leading jet mass (GeV);Events", 20, 0, 100}, "Jet1_mass", "eventWeight_notau", weightstr, minstep_S1, maxstep);
        add1DHist({"h_jet1_btag_notausf", ";b-tag score of leading jet;Events", 20, 0, 1.0}, "Jet1_btagPNetB", "eventWeight_notau", weightstr, minstep_S1, maxstep);
        // DNN variables (no tau SF)
        add1DHist({"h_lepmet_dPhi_notausf", ";|#Delta#phi(lep, MET)|;Events", 16, 0, 3.2}, "lepMET_dPhi", "eventWeight_notau", weightstr, minstep_S1, maxstep);
    }

    //for all the other nominal histograms with tauSF
    if (_syst == "all" or _syst == "theory") {
        syst_weight.insert(syst_weight.end(), sf_weight_tau.begin(), sf_weight_tau.end());
        if (_applytauFF) syst_weight.insert(syst_weight.end(), sf_weight_FF.begin(), sf_weight_FF.end());
    }

    cout << "Variations to take care :";
    for (auto i : syst_weight) cout << i << " ";
    cout << endl;

    maxstep = "";

    for (std::string weightstr : syst_weight) {
        if (weightstr.find("notoppt") != std::string::npos) continue;

        add1DHist({"h_nevents", ";Number of events;Events", 2, -0.5, 1.5}, "one", "eventWeight", weightstr, minstep_S1, maxstep);
        add1DHist({"h_nvtx", ";Number of primary vertex;Events", 70, 0.0, 70.0}, "PV_npvsGood", "eventWeight", weightstr, minstep_S1, maxstep);
        add1DHist({"h_puppimet_pt", ";PuppiMET (GeV);Events", 20, 0, 400}, "PuppiMET_pt", "eventWeight", weightstr, minstep_S1, maxstep);
        add1DHist({"h_puppisum_et", ";Sum ET;Events", 50, 0.0, 5000.0}, "PuppiMET_sumEt", "eventWeight", weightstr, minstep_S1, maxstep);
        add1DHist({"h_puppimet_phi", ";PuppiMET #phi;Events", 20, -3.2, 3.2}, "PuppiMET_phi", "eventWeight", weightstr, minstep_S1, maxstep);

        add1DHist({"h_ncleantaupass", ";#tau_{h} multiplicity;Events", 5, 0.0, 5.0}, "ncleantaupass", "eventWeight", weightstr, minstep_S1, maxstep);
        add1DHist({"h_ncleanjetspass", ";Jet multiplicity;Events", 10, 0.0, 10.0}, "ncleanjetspass", "eventWeight", weightstr, minstep_S1, maxstep);
        add1DHist({"h_ncleanbjetspass", ";b-tagged jet multiplicity;Events", 5, 0.0, 5.0}, "ncleanbjetspass", "eventWeight", weightstr, minstep_S1, maxstep);

        if (_isMuonCh) {
            add1DHist({"h_nmuonpass", ";Muon multiplicity;Events", 5, 0.0, 5.0}, "nmuonpass", "eventWeight", weightstr, minstep_S1, maxstep);
            add1DHist({"h_muon1_pt", ";Muon p_{T} (GeV);Events", 10, 0, 200}, "Muon1_pt", "eventWeight", weightstr, minstep_S1, maxstep);
            add1DHist({"h_muon1_eta", ";Muon #eta;Events", 20, -2.4, 2.4}, "Muon1_eta", "eventWeight", weightstr, minstep_S1, maxstep);
        } else {
            add1DHist({"h_nelepass", ";electron multiplicity;Events", 5, 0.0, 5.0}, "nelepass", "eventWeight", weightstr, minstep_S1, maxstep);
            add1DHist({"h_electron1_pt", ";Electron p_{T} (GeV);Events", 10, 0, 200}, "Electron1_pt", "eventWeight", weightstr, minstep_S1, maxstep);
            add1DHist({"h_electron1_eta", ";Electron #eta;Events", 20, -2.4, 2.4}, "Electron1_eta", "eventWeight", weightstr, minstep_S1, maxstep);
        }

        title_tmp =  std::string(";m_{T}(")+lep+", MET) (GeV);Events";
        add1DHist({"h_lepMET_mt", title_tmp.c_str(), 20, 0, 400}, "lepMET_mt", "eventWeight", weightstr, minstep_S1, maxstep);

        add1DHist({"h_tau1_pt", ";#tau_{h} p_{T} (GeV);Events", 10, 0, 200}, "Tau1_pt", "eventWeight", weightstr, minstep_S2, maxstep);
        add1DHist({"h_tau1_eta", ";#tau_{h} #eta;Events", 25, -2.5, 2.5}, "Tau1_eta", "eventWeight", weightstr, minstep_S2, maxstep);
        add1DHist({"h_tau1_mass", ";m_{#tau_{h}} (GeV);Events", 20, 0, 100}, "Tau1_mass", "eventWeight", weightstr, minstep_S2, maxstep);
        add1DHist({"h_tau1_decayMode", ";Decaymode of #tau_{h};Events", 15, 0, 15}, "Tau1_decayMode", "eventWeight", weightstr, minstep_S2, maxstep);

        title_tmp = std::string(";#Delta#eta(")+lep+", #tau_{h});Events";
        add1DHist({"h_leptau_dEta", title_tmp.c_str(), 25, -5, 5}, "leptau_dEta", "eventWeight", weightstr, minstep_S2, maxstep);
        title_tmp = std::string(";#Delta#phi(")+lep+", #tau_{h});Events";
        add1DHist({"h_leptau_dPhi", title_tmp.c_str(), 20, -3.2, 3.2}, "leptau_dPhi", "eventWeight", weightstr, minstep_S2, maxstep);
        title_tmp = std::string(";#Delta R(")+lep+", #tau_{h});Events";
        add1DHist({"h_leptau_dR", title_tmp.c_str(), 20, 0, 4.0}, "leptau_dR", "eventWeight", weightstr, minstep_S2, maxstep);
        title_tmp = std::string(";Mass of ")+lep+" + #tau_{h} (GeV);Events";
        add1DHist({"h_leptau_mass", title_tmp.c_str(), 20, 0, 500}, "leptau_mass", "eventWeight", weightstr, minstep_S2, maxstep);
        add1DHist({"h_leptau_mass_blind", title_tmp.c_str(), 20, 0, 500}, "leptau_mass_blind", "eventWeight", weightstr, minstep_S2, maxstep);

        add1DHist({"h_jet1_pt", ";Leading jet p_{T} (GeV);Events", 20, 0, 400}, "Jet1_pt", "eventWeight", weightstr, minstep_S1, maxstep);
        add1DHist({"h_jet1_eta", ";Leading jet #eta;Events", 20, -2.4, 2.4}, "Jet1_eta", "eventWeight", weightstr, minstep_S1, maxstep);
        add1DHist({"h_jet1_mass", ";Leading jet mass (GeV);Events", 20, 0, 100}, "Jet1_mass", "eventWeight", weightstr, minstep_S1, maxstep);
        add1DHist({"h_jet1_btag", ";b-tag score of leading jet;Events", 20, 0, 1.0}, "Jet1_btagPNetB", "eventWeight", weightstr, minstep_S1, maxstep);

        add1DHist({"h_jet2_pt", ";Subleading jet p_{T} (GeV);Events", 20, 0, 400}, "Jet2_pt", "eventWeight", weightstr, minstep_S4, maxstep);
        add1DHist({"h_jet2_eta", ";Subleading jet #eta;Events", 20, -2.4, 2.4}, "Jet2_eta", "eventWeight", weightstr, minstep_S4, maxstep);
        add1DHist({"h_jet2_mass", ";Subleading jet mass (GeV);Events", 20, 0, 100}, "Jet2_mass", "eventWeight", weightstr, minstep_S4, maxstep);
        add1DHist({"h_jet2_btag", ";b-tag score of subleading jet;Events", 20, 0, 1.0}, "Jet2_btagPNetB", "eventWeight", weightstr, minstep_S4, maxstep);

        add1DHist({"h_jet3_pt", ";Subsubleading jet p_{T} (GeV);Events", 20, 0, 400}, "Jet3_pt", "eventWeight", weightstr, minstep_S4, maxstep);
        add1DHist({"h_jet3_eta", ";Subsubleading jet #eta;Events", 20, -2.4, 2.4}, "Jet3_eta", "eventWeight", weightstr, minstep_S4, maxstep);
        add1DHist({"h_jet3_mass", ";Subsubleading jet mass (GeV);Events", 20, 0, 100}, "Jet3_mass", "eventWeight", weightstr, minstep_S4, maxstep);
        add1DHist({"h_jet3_btag", ";b-tag score of subsubleading jet;Events", 20, 0, 1.0}, "Jet3_btagPNetB", "eventWeight", weightstr, minstep_S4, maxstep);

        add1DHist({"h_bjet1_pt", ";b-tagged jet p_{T} (GeV);Events", 20, 0, 400}, "bJet1_pt", "eventWeight", weightstr, minstep_S5, maxstep);
        add1DHist({"h_bjet1_eta", ";b-tagged jet #eta;Events", 20, -2.4, 2.4}, "bJet1_eta", "eventWeight", weightstr, minstep_S5, maxstep);
        add1DHist({"h_bjet1_mass", ";b-tagged jet mass (GeV);Events", 20, 0, 100}, "bJet1_mass", "eventWeight", weightstr, minstep_S5, maxstep);

        add1DHist({"h_jet_ht", ";Jet HT (GeV);Events", 48, 40, 1000}, "Jet_HT", "eventWeight", weightstr, minstep_S1, maxstep);
        add1DHist({"h_st_met", ";S_{T}^{MET} (GeV);Events", 28, 100, 1500}, "st_met", "eventWeight", weightstr, minstep_S4, maxstep);
        // Fiilld with the same st_met, to be drawn with "WIDTH" option.
        add1DHist({"h_st_met_binwidth", ";S_{T}^{MET};Events / GeV", 28, 100, 1500}, "st_met", "eventWeight", weightstr, minstep_S4, maxstep);

        // ─── DNN kinematic variable histograms ──────────────────────────────
        // Angular variables (available from S2, after tau selection)
        add1DHist({"h_lepmet_dPhi", ";|#Delta#phi(lep, MET)|;Events",    16, 0, 3.2}, "lepMET_dPhi", "eventWeight", weightstr, minstep_S2, maxstep);
        add1DHist({"h_taumet_dPhi", ";|#Delta#phi(#tau_{h}, MET)|;Events",16, 0, 3.2}, "tauMET_dPhi", "eventWeight", weightstr, minstep_S2, maxstep);

        // b-jet topology variables (available from S5, after b-tagging)
        add1DHist({"h_lepbjet_dR",  ";#DeltaR(lep, b-jet);Events",    20, 0, 5.0}, "lepbjet_dR",  "eventWeight", weightstr, minstep_S5, maxstep);
        add1DHist({"h_taubjet_dR",  ";#DeltaR(#tau_{h}, b-jet);Events",20, 0, 5.0}, "taubjet_dR",  "eventWeight", weightstr, minstep_S5, maxstep);
        add1DHist({"h_leptaubjet1_mass", ";m(lep+#tau_{h}+b) (GeV);Events", 30, 0, 600}, "leptaubjet1_mass", "eventWeight", weightstr, minstep_S5, maxstep);
        add1DHist({"h_bjet1_btag",   ";b-tag score of b-jet;Events",    20, 0, 1.0}, "bJet1_btagScore","eventWeight",weightstr, minstep_S5, maxstep);

        // Histogram of Top mass reconstruction
        add1DHist({"h_chi2", ";Minimum #chi^{2};Events", 20, 0, 1000}, "chi2", "eventWeight", weightstr, minstep_S5, maxstep);
        add1DHist({"h_chi2_SMTop_mass", ";SM top quark mass (GeV);Events", 20, 80, 880}, "chi2_SMTop_mass", "eventWeight", weightstr, minstep_S5, maxstep);
        add1DHist({"h_chi2_SMTop_pt", ";SM top quark pt (GeV);Events", 20, 0, 400}, "chi2_SMTop_pt", "eventWeight", weightstr, minstep_S5, maxstep);
        add1DHist({"h_chi2_SMTop_pt_notoppt", ";SM top quark pt (GeV);Events", 20, 0, 400}, "chi2_SMTop_pt", "eventWeight_notoppt", "", minstep_S5, maxstep);
        add1DHist({"h_chi2_SMW_mass", ";SM W_{had} mass (GeV);Events", 20, 0, 400}, "chi2_SMW_mass", "eventWeight", weightstr, minstep_S5, maxstep);
        add1DHist({"h_chi2_wqq_dEta", ";#Delta#eta of jets from W;Events", 25, -5, 5}, "chi2_wqq_dEta", "eventWeight", weightstr, minstep_S5, maxstep);
        add1DHist({"h_chi2_wqq_dPhi", ";#Delta#phi of jets from W;Events;", 20, -4, 4}, "chi2_wqq_dPhi", "eventWeight", weightstr, minstep_S5, maxstep);
        add1DHist({"h_chi2_wqq_dR", ";#Delta R of jets from W;Events", 20, 0, 4.0}, "chi2_wqq_dR", "eventWeight", weightstr, minstep_S5, maxstep);
    }
}

double TopLFVAnalyzer::tauFF(std::string year_, std::string ch_, std::string unc_, int direction_,
                              floats &tau_pt_, floats &tau_gen_pt_, uchars &tau_dm_) {
    // For genuine tau or prompt e/mu faking tau (Tau_genPartFlav 1..5): FF and uncertainty are always 1.0.
    if (tau_gen_pt_.size() > 0) return 1.0;

    // Guard: must have at least one selected tau (decay mode is mandatory).
    // In practice selectTaus guarantees this, but be defensive.
    if (tau_dm_.size() == 0) {
        std::cout << "tauFF: tau_dm_ is empty — returning 1.0" << std::endl;
        return 1.0;
    }

    if (abs(direction_) != 1 && direction_ != 0) return 1.0;

    // ── Static JSON-backed cache (loaded once per process) ────────
    // Key layout: map_ff[ch_key][dm_key][year][unc]
    // ch_key ∈ {"electron_ch", "muon_ch"}
    // unc ∈ {"nom", "stat", "syst"} — stat/syst stored as absolute fractional values.
    using YearMap = std::map<std::string, std::map<std::string, double>>;
    static std::map<std::string, std::map<std::string, YearMap>> map_ff;
    static bool loaded = false;

    if (!loaded) {
        const std::string ffPath = "data/TauFF/tau_fake_factors_run3.json";
        std::ifstream fin(ffPath);
        if (!fin.good()) {
            std::cerr << "[ERROR] tauFF: cannot open " << ffPath << std::endl;
            throw std::runtime_error("[ERROR] [tauFF] Missing tau fake factors payload: " + ffPath);
        }
        Json::Value root;
        fin >> root;
        // Traverse: root[ch_key][dm_key][yr][unc]
        for (const auto &chKey : root.getMemberNames()) {
            if (chKey.rfind("_comment", 0) == 0) continue;
            const Json::Value &chNode = root[chKey];
            for (const auto &dmKey : chNode.getMemberNames()) {
                if (dmKey.rfind("_comment", 0) == 0) continue;
                const Json::Value &dmNode = chNode[dmKey];
                for (const auto &yr : dmNode.getMemberNames()) {
                    const Json::Value &yrNode = dmNode[yr];
                    if (yrNode.isNull()) continue;
                    for (const auto &unc : yrNode.getMemberNames()) {
                        map_ff[chKey][dmKey][yr][unc] = yrNode[unc].asDouble();
                    }
                }
            }
        }
        loaded = true;
    }

    // ── Channel key ───────────────────────────────────────────────
    // ch_ contains the full channel string (e.g. "muon", "electron").
    std::string chKey;
    if      (ch_.find("muon")     != std::string::npos) chKey = "muon_ch";
    else if (ch_.find("electron") != std::string::npos) chKey = "electron_ch";
    else {
        std::cerr << "[ERROR] tauFF: unknown channel " << ch_ << std::endl;
        throw std::runtime_error("[ERROR] [tauFF] Unknown channel: " + ch_);
    }

    // ── Decay-mode key ────────────────────────────────────────────
    std::string dmKey;
    const int dm = static_cast<int>(tau_dm_[0]);
    if      (dm == 0)  dmKey = "dm0";
    else if (dm == 1)  dmKey = "dm1";
    else if (dm == 2)  dmKey = "dm1";  // 1-prong + 2 pi0: physically close to dm1, hedge against rare occurrences
    else if (dm == 10) dmKey = "dm10";
    else if (dm == 11) dmKey = "dm11";
    else {
        std::cerr << "[ERROR] tauFF: unsupported decay mode " << dm << std::endl;
        throw std::runtime_error("[ERROR] [tauFF] Unsupported tau decay mode: " + std::to_string(dm));
    }

    // ── Era key normalization ──────────────────────────────────────
    // Run3-combined mode: year_ parameter is INTENTIONALLY IGNORED.
    // All eras share a single combined Run3 fake factor.
    // year_ is kept in the signature for forward-compatibility (per-era mode can be
    // re-enabled by uncommenting the lines below).
    (void)year_;  // suppress unused-parameter warning
    std::string yrKey = "Run3";
    //if      (year_ == "2022_preEE")    yrKey = "2022_preEE";
    //else if (year_ == "2022_postEE")   yrKey = "2022_postEE";
    //else if (year_ == "2023_preBPix")  yrKey = "2023_preBPix";
    //else if (year_ == "2023_postBPix") yrKey = "2023_postBPix";
    //else if (year_ == "2024")          yrKey = "2024";

    // Guard for missing entries
    if (map_ff.find(chKey) == map_ff.end() ||
        map_ff.at(chKey).find(dmKey) == map_ff.at(chKey).end() ||
        map_ff.at(chKey).at(dmKey).find(yrKey) == map_ff.at(chKey).at(dmKey).end()) {
        std::cerr << "[ERROR] tauFF: no entry for ch=" << chKey
                  << " dm=" << dmKey << " year=" << yrKey << std::endl;
        throw std::runtime_error("[ERROR] [tauFF] Missing fake factor entry for ch=" + chKey + " dm=" + dmKey + " year=" + yrKey);
    }

    // ── Return value ──────────────────────────────────────────────
    const auto &entry = map_ff.at(chKey).at(dmKey).at(yrKey);
    const double nom = entry.at("nom");
    if (unc_ == "nom") {
        // Clamp unphysical negative FF to 0 (can arise from fit fluctuations in low-stats eras)
        if (nom < 0.0) {
            std::cout << "tauFF: nom < 0 (" << nom << ") for ch=" << chKey
                      << " dm=" << dmKey << " yr=" << yrKey << " — clamping to 0.0" << std::endl;
            return 0.0;
        }
        return nom;
    } else {
        const double frac = entry.at(unc_);   // absolute fractional uncertainty (always >= 0)
        double result = 1.0;
        if (direction_ ==  1) result = 1.0 + frac;
        if (direction_ == -1) result = std::max(0.0, 1.0 - frac);
        return result;
    }
    return 1.0;
}

