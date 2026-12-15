# Signal vs. proxy classifier, step 1 (signal side).
# Dump a flat per-jet ntuple of the signal jets WITHOUT muon tagging, trigger and tau21 requirements,
# in the msoftdrop window and above the pt threshold of the calibration.
# The ntuple is used, together with the one of ntuple_proxy_HHbbbb_2024.py, to train the DNN in mutag_calib/dnn.
from pocket_coffea.utils.configurator import Configurator
from pocket_coffea.lib.cut_functions import get_nObj_min, get_nPVgood, goldenJson, eventFlags
from pocket_coffea.parameters.cuts import passthrough
from pocket_coffea.lib.categorization import CartesianSelection, MultiCut

from pocket_coffea.lib.calibrators.common.common import JetsCalibrator
from mutag_calib.lib.calibrators import FixedJetsSoftdropMassCalibrator as JetsSoftdropMassCalibrator
from pocket_coffea.lib.weights.common.common import common_weights
from pocket_coffea.parameters.histograms import *
import mutag_calib
from mutag_calib.configs.fatjet_base.custom.cuts import get_nObj_minmsd, get_ptbin, get_msdbin
import mutag_calib.workflows.signal_proxy_ntuple as workflow
from mutag_calib.workflows.signal_proxy_ntuple import signalNtupleProcessor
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
                                                f"{localdir}/params/mutag_calibration_HHbbbb_2024.yaml",
                                                f"{localdir}/params/plotting_style.yaml",
                                                update=True)

# All the coupling points of the ggF HH->4b signal (the SM one is c2-0p00-kl-1p00)
import json
with open(f"{datasets_dir}/signal_GluGluHHto4B_Par_boosted_skimmed_2024.json") as f:
    samples = sorted({d["metadata"]["sample"] for d in json.load(f).values()})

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
}

# Categories: msoftdrop windows of the calibration, inclusive in pt (pt > preselection threshold)
categories = {f"msd-{msd_low}to{msd_high}" : [get_msdbin(msd_low, msd_high)] for msd_low, msd_high in msd_binning}

cfg = Configurator(
    parameters = parameters,
    datasets = {
        "jsons": [f"{datasets_dir}/signal_GluGluHHto4B_Par_boosted_skimmed_2024.json"],
        "filter" : {
            "samples": samples,
            "samples_exclude" : [],
            "year": [year]
        },
        "subsamples": {}
    },

    workflow = signalNtupleProcessor,
    workflow_options = workflow_options,

    skim = [get_nPVgood(1),
            eventFlags,
            goldenJson,
            get_nObj_min(1, 200., "FatJet"),
            get_nObj_minmsd(1, 30., "FatJet")],  # no muon and no trigger requirement on the signal

    preselections = [get_nObj_min(1, parameters.object_preselection["FatJet"]["pt"], "FatJetGood")],
    categories = categories,

    weights_classes = common_weights,
    weights = {
        "common": {
            "inclusive": ["genWeight","lumi","XS","pileup"],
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
