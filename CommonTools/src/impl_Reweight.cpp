#include "NanoAODAnalyzerrdframe.h"
#include <iostream>
#include <algorithm>
#include <vector>
#include <fstream>
#include <sstream>
#include <random>
#include <chrono>
#include <ctime>
#include <typeinfo>
#include <regex>
#include "utility.h"
#include "correction.h"
#include "GEScaleSyst.h"
#include "TCanvas.h"
#include "ROOT/RDFHelpers.hxx"
#include "Math/GenVector/VectorUtil.h"
using namespace std;

void NanoAODAnalyzerrdframe::topPtReweight() {
    // CMS-AN-2024-019 v9 Sec. 5.7 / CMS-AN-2025-214 Sec. 2.2.1: select generator top quarks with status == 62
    _rlm = _rlm.Define("gentopcut", "abs(GenPart_pdgId) == 6 && GenPart_status == 62")
               .Define("GenPart_top_pt", "GenPart_pt[gentopcut]");

    /* Legacy Run 2 LO MadGraph -> NLO POWHEG top pT reweighting (preserved for reference; disabled in Run 3 Option 4A)
    auto topPtLOtoNLO = [](floats toppt)->float {

        float out = 1.0;
        std::vector<float> xbins = {0,50,100,150,200,250,300,350,400,450,500,550,600,800,1000,2000};
        std::vector<float> sfs = {1.1536, 1.0578, 0.993, 0.9373, 0.8881, 0.8456, 0.8087, 0.7809,
                                  0.7559, 0.7388, 0.7247, 0.7245, 0.7124, 0.7284, 0.7317};

        if (toppt.size() != 2) out = 1.0;
        else {
            float pt1 = toppt[0];
            float pt2 = toppt[1];
            if (pt1 >= 2000) pt1 = 1999;
            if (pt2 >= 2000) pt2 = 1999;
            int xbin1 = (std::upper_bound(xbins.begin(), xbins.end(), pt1)-1) - xbins.begin();
            int xbin2 = (std::upper_bound(xbins.begin(), xbins.end(), pt2)-1) - xbins.begin();
            out = std::sqrt(sfs.at(xbin1) * sfs.at(xbin2));
        }
        return out;
    };
    */

    auto topPtNLOtoNNLO = [](floats toppt)->floats {

        floats out;
        out.reserve(3);
        if (toppt.size() != 2) {
            out.emplace_back(1.0); out.emplace_back(1.0); out.emplace_back(1.0);
        } else {
            float pt1 = toppt[0];
            float pt2 = toppt[1];
            // 13 TeV NNLO QCD + NLO EW reweighting (CMS Top PAG)
            double sf13_1 = 0.103 * std::exp(-0.0118 * pt1) - 0.000134 * pt1 + 0.973;
            double sf13_2 = 0.103 * std::exp(-0.0118 * pt2) - 0.000134 * pt2 + 0.973;
            // 13 -> 13.6 TeV extrapolation (CMS-AN-2024-019 v9 Sec. 5.7, CMS-AN-2025-214 Sec. 2.2.1; unclamped)
            double sf136_1 = 0.991 + 0.000075 * pt1;
            double sf136_2 = 0.991 + 0.000075 * pt2;
            double nom_w1 = sf13_1 * sf136_1;
            double nom_w2 = sf13_2 * sf136_2;
            float nom_weight = static_cast<float>(std::sqrt(nom_w1 * nom_w2));
            out.emplace_back(nom_weight);

            // CMS-AN-2024-019: difference w.r.t. uncorrected shape (w = 1.0), symmetrised.
            // Up = 2*nom_weight - 1.0 (2x correction), Down = 1.0 (uncorrected, 0x correction).
            // Preserves exact bin-by-bin symmetry H_up - H_nom = -(H_dn - H_nom) by linearity.
            float up = 2.0f * nom_weight - 1.0f;
            float dn = 1.0f;
            out.emplace_back(up); out.emplace_back(dn);

            /* Legacy TOP-22-003 (ANv16) scale-variation lookup table (superseded by CMS-AN-2024-019 prescription above):
            std::vector<float> xbins = {0,100,200,300,400,500,600,700,800,900,1000,1100,1200,1300,1400,
                                        1500,1600,1700,1800,1900,2000,2100,2200,2300,2400,2500};
            std::vector<float> unc_up = {0, 0.2634291, ...};
            std::vector<float> unc_dn = {0, 0.4420274, ...};
            */
        }

        return out;
    };

    // Strip directory prefix so parent directory names containing "LFV" cannot interfere with sample matching
    std::string baseName = _outfilename;
    size_t lastSlash = baseName.find_last_of("/\\");
    if (lastSlash != std::string::npos) baseName = baseName.substr(lastSlash + 1);

    // Apply NNLO+EW (13 -> 13.6 TeV) top pT reweighting to SM POWHEG ttbar only;
    // LO MadGraph TTto*LFV* signals stay unweighted {1.0, 1.0, 1.0} per CMS TOP PAG policy.
    // https://twiki.cern.ch/twiki/bin/view/CMS/TopPtReweighting#TOP_PAG_corrections_based_on_the
    if (baseName.find("TTto") != std::string::npos && baseName.find("LFV") == std::string::npos) {
        _rlm = _rlm.Define("TopPtWeight", topPtNLOtoNNLO, {"GenPart_top_pt"});
    /* Legacy Run 2 TT_LFV LO->NLO+NNLO branch (disabled in Run 3 Option 4A):
    } else if (baseName.find("TT_LFV") != std::string::npos) {
        _rlm = _rlm.Define("TopPtWeight_LO", topPtLOtoNLO, {"GenPart_top_pt"})
                   .Define("TopPtWeight_NLO", topPtNLOtoNNLO, {"GenPart_top_pt"})
                   .Define("TopPtWeight", "floats v{TopPtWeight_LO * TopPtWeight_NLO[0],\
                                                    TopPtWeight_NLO[1] + (TopPtWeight_LO - 1) * TopPtWeight_NLO[0],\
                                                    TopPtWeight_NLO[2] + (TopPtWeight_LO - 1) * TopPtWeight_NLO[0]};\
                                                    return v;");
    */
    } else {
        _rlm = _rlm.Define("TopPtWeight", "floats v{1.0, 1.0, 1.0}; return v;");
    }
}


