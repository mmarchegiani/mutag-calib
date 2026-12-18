# Fit templates for the mutag calibration with the pTrel of the leading muon as fit variable, instead of mSV.
# Same as fit_templates_HHbbbb_2024.py (same selection, categories and 3D (pt, eta, tau21) reweighting), with
# additional 2D (pTrel, tau21) histograms, one for each pTrel binning defined in `ptrel_binnings`.
# To build the datacards with a given binning:
#   python mutag_calib/scripts/create_datacards.py output_all.coffea --variable FatJetGood_ptrel_leadmuon_tau21_<binning> --years 2024
from pocket_coffea.utils.configurator import Configurator
from pocket_coffea.lib.cut_definition import Cut
from pocket_coffea.lib.cut_functions import get_nObj_eq, get_nObj_min, get_HLTsel, get_nPVgood, goldenJson, eventFlags
from pocket_coffea.parameters.cuts import passthrough
from pocket_coffea.lib.categorization import CartesianSelection, MultiCut

from pocket_coffea.lib.calibrators.common.common import JetsCalibrator
from mutag_calib.lib.calibrators import FixedJetsSoftdropMassCalibrator as JetsSoftdropMassCalibrator
from pocket_coffea.lib.weights.common.common import common_weights
from pocket_coffea.parameters.histograms import *
import mutag_calib
from mutag_calib.configs.fatjet_base.custom.cuts import get_ptmsd, get_ptmsd_window, get_two_jet_ptmsd, get_mregbin, get_nObj_minmsd, get_flavor, get_ptbin, get_msdbin
from mutag_calib.configs.fatjet_base.custom.functions import get_inclusive_wp, get_tagger_pass
from mutag_calib.configs.fatjet_base.custom.weights import SF_trigger_prescale
import mutag_calib.workflows.mutag_oneMuAK8_processor as workflow
from mutag_calib.workflows.mutag_oneMuAK8_processor import mutagAnalysisOneMuonInAK8Processor
import numpy as np
import os

localdir = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))

# Loading default parameters
from pocket_coffea.parameters import defaults
default_parameters = defaults.get_default_parameters()
defaults.register_configuration_dir("config_dir", localdir+"/params")

parameters = defaults.merge_parameters_from_files(default_parameters,
                                                f"{localdir}/params/object_preselection_HHbbbb.yaml",
                                                f"{localdir}/params/jets_calibration.yaml",
                                                f"{localdir}/params/triggers_run3.yaml",
                                                f"{localdir}/params/triggers_prescales_run3.yaml",
                                                f"{localdir}/params/ptetatau21_reweighting_HHbbbb.yaml",
                                                f"{localdir}/params/mutag_calibration_HHbbbb_2024.yaml",
                                                f"{localdir}/params/plotting_style.yaml",
                                                update=True)

samples = [
    "QCD_Madgraph",
    "QCD_MuEnriched",
    "DATA_BTagMu",
    "VJets",
    "TTto4Q",
    "SingleTop",
    "GluGluHHto4B_Par-c2-0p00-kl-1p00-kt-1p00_TuneCP5_13p6TeV_powheg-pythia8",
]

subsamples = {}
for s in filter(lambda x: 'DATA_BTagMu' not in x and 'GluGlu' not in x, samples):
    subsamples[s] = {f"{s}_{f}" : [get_flavor(f)] for f in ['l', 'c', 'b', 'cc', 'bb']}

variables = {
    #**count_hist(name="nFatJetGood", coll="FatJetGood",bins=10, start=0, stop=10),
    #**count_hist(coll="FatJetGoodNMuon1",bins=10, start=0, stop=10),
    #**count_hist(coll="FatJetGoodNMuon2",bins=10, start=0, stop=10),
    #**count_hist(coll="FatJetGoodNMuonSJ1",bins=10, start=0, stop=10),
    #**count_hist(coll="FatJetGoodNMuonSJUnique1",bins=10, start=0, stop=10),
}

#collections = ["FatJetGoodNMuon1", "FatJetGoodNMuon2", "FatJetGoodNMuonSJ1", "FatJetGoodNMuonSJUnique1"]
collections = ["FatJetGood"]

# Binnings of the pTrel fit variable [GeV]. The pTrel is computed with respect to the AK8 jet axis, hence
# the range up to 40 GeV: light peaks at ~2 GeV, c+cc at ~3 GeV, b+bb at ~4.5 GeV (6-7.5 GeV in the pass
# regions) with a tail up to ~30 GeV. Less than 0.2% of the jets are above 40 GeV (overflow).
# The flavor separation is almost independent of the binning, which is therefore driven by the MC statistics
# of the pass regions: the variable binnings follow the falling spectrum.
tau21_bins = [0, 0.1, 0.15, 0.2, 0.25, 0.3, 0.35, 0.4, 0.45, 0.5, 0.55, 0.6, 0.65, 0.7, 0.75, 0.8, 0.85, 0.9, 0.95, 1]
ptrel_binnings = {
    # Fine uniform binnings, to be merged in the datacard script (--rebin-max-relerr)
    "uniform0p5" : np.arange(0, 40.5, 0.5).tolist(),
    "uniform1" : np.arange(0, 41, 1.0).tolist(),
    # Variable binnings: 20, 13 and 8 bins
    "var20" : [0, 0.5, 1, 1.5, 2, 2.5, 3, 3.5, 4, 5, 6, 7, 8, 10, 12, 14, 17, 20, 25, 30, 40],
    "var13" : [0, 1, 2, 3, 4, 5, 6, 8, 10, 13, 16, 20, 25, 40],
    "var8" : [0, 1.5, 3, 4.5, 6, 9, 13, 20, 40],
}

for coll in collections:
    variables.update(**fatjet_hists(coll=coll))
    variables[f"{coll}_pt"] = HistConf([Axis(name=f"{coll}_pt", coll=coll, field="pt",
                                                    label=r"FatJet $p_{T}$ [GeV]", bins=list(range(250, 1010, 10)))]
    )
    variables[f"{coll}_msoftdrop"] = HistConf([Axis(name=f"{coll}_msoftdrop", coll=coll, field="msoftdrop",
                                                           label=r"FatJet $m_{SD}$ [GeV]", bins=list(range(0, 410, 10)))]
    )
    variables[f"{coll}_msoftdrop_raw"] = HistConf([Axis(name=f"{coll}_msoftdrop_raw", coll=coll, field="msoftdrop_raw",
                                                           label=r"FatJet $m_{SD}$ [GeV]", bins=list(range(0, 410, 10)))]
    )
    variables[f"{coll}_tau21"] = HistConf([Axis(name=f"{coll}_tau21", coll=coll, field="tau21",
                                                           label=r"FatJet $\tau_{21}$", bins=[0, 0.10, 0.15, 0.20, 0.25, 0.30, 0.35, 
                                                           0.40, 0.45, 0.50, 0.55, 0.60, 0.65, 0.70, 0.75, 0.80, 0.85, 0.9, 0.95, 1])]
    )
    variables[f"{coll}_ptrel_leadmuon"] = HistConf([Axis(name=f"{coll}_ptrel_leadmuon", coll=coll, field="ptrel_leadmuon",
                                                           label=r"Leading muon $p_{T}^{rel}$ [GeV]", bins=80, start=0, stop=40)]
    )
    variables[f"{coll}_logsumcorrSVmass"] = HistConf(
        [ Axis(coll="FatJetGood", field="logsumcorrSVmass", label=r"log($\sum({m^{corr}_{SV}})$)", bins=42, start=-2.4, stop=6) ]
    )
    variables[f"{coll}_logsumcorrSVmass_tau21"] = HistConf(
        [ Axis(coll="FatJetGood", field="logsumcorrSVmass", label=r"log($\sum({m^{corr}_{SV}})$)", bins=42, start=-2.4, stop=6),
          Axis(coll="FatJetGood", field="tau21", label=r"$\tau_{21}$", type="variable", bins=[0, 0.1, 0.15, 0.2, 0.25, 0.3, 0.35, 0.4, 0.45, 0.5, 0.55, 0.6, 0.65, 0.7, 0.75, 0.8, 0.85, 0.9, 0.95, 1]) ]
    )
    # (pTrel, tau21) histograms: fit templates as a function of the tau21 cut, as for mSV
    for binning_name, ptrel_bins in ptrel_binnings.items():
        variables[f"{coll}_ptrel_leadmuon_tau21_{binning_name}"] = HistConf(
            [ Axis(coll="FatJetGood", field="ptrel_leadmuon", label=r"Leading muon $p_{T}^{rel}$ [GeV]", type="variable", bins=ptrel_bins),
              Axis(coll="FatJetGood", field="tau21", label=r"$\tau_{21}$", type="variable", bins=tau21_bins) ]
        )
    variables[f"{coll}_globalParT3_XbbVsQCD"] = HistConf([Axis(name=f"{coll}_globalParT3_XbbVsQCD", coll=coll, field="globalParT3_XbbVsQCD",
                                                    label=r"FatJet globalParT3_XbbVsQCD score", bins=np.linspace(0,1,101).tolist())]
    )
    variables[f"{coll}_particleNet_XbbVsQCD"] = HistConf([Axis(name=f"{coll}_particleNet_XbbVsQCD", coll=coll, field="particleNet_XbbVsQCD",
                                                    label=r"FatJet particleNet_XbbVsQCD score", bins=np.linspace(0,1,101).tolist())]
    )

# Build dictionary of workflow options
# We reweigh histograms differently depending whether:
# - The histogram contains the whole jet collection ("all")
workflow_options = {
    "histograms_to_reweigh" : {
        "by_pos" : {
            "all" : [name for name in variables.keys() if name.startswith("FatJetGood_") and not name.endswith(("_1", "_2"))]
        }
    }
}

taggers = parameters["mutag_calibration"]["taggers"]

# Note: Here we assume that the pt binning and WPs are the same for all the eras!
# To be changed in the future if the WP is a function of the data taking year
pt_binning = parameters["mutag_calibration"]["pt_binning"]["2024"]
msd_binning = parameters["mutag_calibration"]["msd_binning"]["2024"]
wp_dict = parameters["mutag_calibration"]["wp"]["2024"]
if "wp_fail_mode" in parameters["mutag_calibration"].keys():
    fail_mode = parameters["mutag_calibration"]["wp_fail_mode"]
else:
    fail_mode = "lower-upper"

common_cats = {
    "inclusive" : [passthrough],
    # "pt300msd40" : [get_ptmsd(300., 40.)],
    # "pt300msd60" : [get_ptmsd(300., 60.)],
    # "pt300msd80" : [get_ptmsd(300., 80.)],
    # "pt300msd100" : [get_ptmsd(300., 100.)],
    # "pt300msd80to170" : [get_ptmsd_window(300., 80., 170.)],
    # "pt250msd50mreg50to200bbtag05": [get_ptmsd(250., 50.), get_mregbin(50., 200.), get_tagger_pass(["btag"], 0.05)],
    # "pt250msd50mreg50to200": [get_ptmsd(250., 50.), get_mregbin(50., 200.)],
    "pt250msd100to150mreg50to200": [get_ptmsd_window(250., 100., 150.), get_mregbin(50., 200.)],
}

# Define cuts to select bins in pt
cuts_pt = []
cuts_names_pt = []
for pt_low, pt_high in pt_binning:
    cuts_pt.append(get_ptbin(pt_low, pt_high))
    cuts_names_pt.append(f'Pt-{pt_low}to{pt_high}')

# Define cuts to select bins in msoftdrop
cuts_msd = []
cuts_names_msd = []
for msd_low, msd_high in msd_binning:
    cuts_msd.append(get_msdbin(msd_low, msd_high))
    cuts_names_msd.append(f'msd-{msd_low}to{msd_high}')

# Define cuts to select bins in tagger WPs
cuts_tagger = []
cuts_names_tagger = []
for tagger in taggers:
    for wp, wp_value in wp_dict[tagger].items():
        for region in ["pass", "fail"]:
            if "-" in str(wp_value):
                wp_low, wp_high = wp_value.split("-")
                cuts_tagger.append(get_inclusive_wp(tagger, (float(wp_low), float(wp_high)), region, fail_mode))
            else:
                cuts_tagger.append(get_inclusive_wp(tagger, float(wp_value), region))
            cuts_names_tagger.append(f"{tagger}-{wp}-{region}")

# Define multicuts for pt, msd and tagger WPs
multicuts = [
    MultiCut(name="msd",
             cuts=cuts_msd,
             cuts_names=cuts_names_msd),
    MultiCut(name="pt",
             cuts=cuts_pt,
             cuts_names=cuts_names_pt),
    MultiCut(name="tagger",
             cuts=cuts_tagger,
             cuts_names=cuts_names_tagger),
]

cfg = Configurator(
    parameters = parameters,
    datasets = {
        # Central NanoAOD files, read through the xrootd redirector
        "jsons": ["datasets/MC_QCD_MuEnriched_run3_redirector.json",
                  "datasets/MC_QCD_Madgraph_run3_redirector.json",
                  "datasets/MC_VJets_run3_redirector.json",
                  "datasets/MC_TTto4Q_run3_redirector.json",
                  "datasets/MC_singletop_run3_redirector.json",
                  "datasets/MC_signal_GluGluHHto4B_2024_redirector.json",
                  "datasets/DATA_BTagMu_run3_redirector.json"],
        "filter" : {
            "samples": samples,
            "samples_exclude" : [],
            "year": [
                # '2022_preEE',
                # '2022_postEE',
                # '2023_preBPix',
                # '2023_postBPix',
                '2024'
            ]
        },
        "subsamples": subsamples
    },

    workflow = mutagAnalysisOneMuonInAK8Processor,
    workflow_options = workflow_options,

    skim = [get_nPVgood(1),
            eventFlags,
            goldenJson,
            get_nObj_min(1, 200., "FatJet"),
            get_nObj_minmsd(1, 30., "FatJet"),
            get_nObj_min(1, 3., "Muon"),
            get_HLTsel()],

    preselections = [get_nObj_min(1, parameters.object_preselection["FatJet"]["pt"], "FatJetGood")],
    categories = CartesianSelection(multicuts=multicuts, common_cats=common_cats),

    weights_classes = common_weights + [SF_trigger_prescale],
    weights = {
        "common": {
            "inclusive": ["genWeight","lumi","XS","sf_trigger_prescale",
                          "pileup"],
            "bycategory" : {
            }
        },
        "bysample": {
            "QCD_Madgraph": {
                "inclusive": ["sf_partonshower_isr", "sf_partonshower_fsr"],
                "bycategory" : {
                }
            },
            "VJets": {
                "inclusive": ["sf_partonshower_isr", "sf_partonshower_fsr"],
                "bycategory" : {
                }
            },
            "TTto4Q": {
                "inclusive": ["sf_partonshower_isr", "sf_partonshower_fsr"],
                "bycategory" : {
                }
            },
            "SingleTop": {
                "inclusive": ["sf_partonshower_isr", "sf_partonshower_fsr"],
                "bycategory" : {
                }
            }
        }
    },

    calibrators = [JetsCalibrator, JetsSoftdropMassCalibrator],
    variations = {
        "weights": {
            "common": {
                "inclusive": ["pileup"],
                "bycategory" : {
                }
            },
            "bysample": {
                "QCD_Madgraph": {
                    "inclusive": ["sf_partonshower_isr", "sf_partonshower_fsr"],
                    "bycategory": {
                    }
                },
                "VJets": {
                    "inclusive": ["sf_partonshower_isr", "sf_partonshower_fsr"],
                    "bycategory": {
                    }
                },
                "TTto4Q": {
                    "inclusive": ["sf_partonshower_isr", "sf_partonshower_fsr"],
                    "bycategory": {
                    }
                },
                "SingleTop": {
                    "inclusive": ["sf_partonshower_isr", "sf_partonshower_fsr"],
                    "bycategory": {
                    }
                }
            }   
        },
        "shape": {
            "common": {
                "inclusive" : ["jet_calibration"]
            }
        }
    },

    variables = variables,

    columns = {}
)

# Registering custom functions
import cloudpickle
cloudpickle.register_pickle_by_value(workflow)
cloudpickle.register_pickle_by_value(mutag_calib)
