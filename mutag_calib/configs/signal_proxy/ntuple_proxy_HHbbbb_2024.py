# Signal vs. proxy classifier, step 1 (proxy side).
# Dump a flat per-jet ntuple of the mu-tagged b+bb MC jets (the proxy of the calibration), in the msoftdrop
# window and above the pt threshold of the calibration. The per-jet weight includes the 3D (pt, eta, tau21)
# reweighting of the QCD. The tau21 cut of the calibration is NOT applied: tau21 is saved in the ntuple.
# The ntuple is used, together with the one of ntuple_signal_HHbbbb_2024.py, to train the DNN in mutag_calib/dnn.
from pocket_coffea.utils.configurator import Configurator
from pocket_coffea.lib.cut_functions import get_nObj_min, get_HLTsel, get_nPVgood, goldenJson, eventFlags
from pocket_coffea.parameters.cuts import passthrough
from pocket_coffea.lib.categorization import CartesianSelection, MultiCut

from pocket_coffea.lib.calibrators.common.common import JetsCalibrator
from mutag_calib.lib.calibrators import FixedJetsSoftdropMassCalibrator as JetsSoftdropMassCalibrator
from pocket_coffea.lib.weights.common.common import common_weights
from pocket_coffea.parameters.histograms import *
import mutag_calib
from mutag_calib.configs.fatjet_base.custom.cuts import get_nObj_minmsd, get_flavor, get_ptbin, get_msdbin
from mutag_calib.configs.fatjet_base.custom.weights import SF_trigger_prescale
import mutag_calib.workflows.signal_proxy_ntuple as workflow
from mutag_calib.workflows.signal_proxy_ntuple import proxyNtupleProcessor
from mutag_calib.configs.signal_proxy.ntuple_common import NTUPLE_COLUMNS
import numpy as np
import os

localdir = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))

# Directory of the dataset definitions. The default files point to the internal PSI T3 door:
# to run from outside PSI (e.g. lxplus) set MUTAG_DATASETS_DIR=datasets/t3se01 (same files, external door t3se01.psi.ch)
datasets_dir = os.environ.get("MUTAG_DATASETS_DIR", "datasets")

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

# MC samples of the b + bb template. QCD_Madgraph is only used for systematics and is not saved.
samples = [
    "QCD_MuEnriched",
    "VJets",
    "TTto4Q",
    "SingleTop",
]

year = "2024"
msd_binning = parameters["mutag_calibration"]["msd_binning"][year]

coll = "FatJetGood"
# Only a control histogram: the jets are saved in the ntuple
variables = {
    f"{coll}_msoftdrop" : HistConf([Axis(name=f"{coll}_msoftdrop", coll=coll, field="msoftdrop",
                                         label=r"FatJet $m_{SD}$ [GeV]", bins=list(range(0, 410, 10)))]),
}

workflow_options = {
    "histograms_to_reweigh" : {
        "by_pos" : {}
    },
    "ntuple_columns" : NTUPLE_COLUMNS,
    "ntuple_flavors" : ["b", "bb"],  # the fitted "b" template is b + bb
}

# Categories: msoftdrop windows of the calibration, inclusive in pt (pt > preselection threshold)
categories = {f"msd-{msd_low}to{msd_high}" : [get_msdbin(msd_low, msd_high)] for msd_low, msd_high in msd_binning}

cfg = Configurator(
    parameters = parameters,
    datasets = {
        "jsons": [f"{datasets_dir}/skimmed_dataset_definition_madgraph.json",
                  f"{datasets_dir}/skimmed_dataset_definition_VJets2024.json",
                  f"{datasets_dir}/skimmed_dataset_definition_2024.json",
                  f"{datasets_dir}/skimmed_dataset_definition.json"],
        "filter" : {
            "samples": samples,
            "samples_exclude" : [],
            "year": [year]
        },
        "subsamples": {}
    },

    workflow = proxyNtupleProcessor,
    workflow_options = workflow_options,

    skim = [get_nPVgood(1),
            eventFlags,
            goldenJson,
            get_nObj_min(1, 200., "FatJet"),
            get_nObj_minmsd(1, 30., "FatJet"),
            get_nObj_min(1, 3., "Muon"),
            get_HLTsel()],

    preselections = [get_nObj_min(1, parameters.object_preselection["FatJet"]["pt"], "FatJetGood")],
    categories = categories,

    weights_classes = common_weights + [SF_trigger_prescale],
    weights = {
        "common": {
            "inclusive": ["genWeight","lumi","XS","sf_trigger_prescale",
                          "pileup"],
            "bycategory" : {
            }
        },
        "bysample": {
        }
    },

    calibrators = [JetsCalibrator, JetsSoftdropMassCalibrator],
    # No systematic variations
    variations = {
        "weights": {
            "common": {
                "inclusive": [],
                "bycategory" : {
                }
            },
            "bysample": {
            }
        },
    },

    variables = variables,

    columns = {}
)

# Registering custom functions
import cloudpickle
cloudpickle.register_pickle_by_value(workflow)
cloudpickle.register_pickle_by_value(mutag_calib)
