"""Processors dumping flat per-jet ntuples for the signal vs. proxy classifier (see mutag_calib/dnn).

The standard pocket-coffea column manager exports per-event weights, while here the selection is
per-jet (the categories are masks on FatJetGood) and the proxy jets carry a per-jet weight from the
3D (pt, eta, tau21) reweighting. The columns are therefore filled by hand: one entry per selected jet.

Workflow options:
  ntuple_columns : list of FatJetGood fields to save
  ntuple_flavors : (optional) list of jet flavors to keep in MC, e.g. ["b", "bb"]. Default: all jets.
"""
import awkward as ak
import numpy as np
from coffea.processor.accumulator import column_accumulator

from mutag_calib.workflows.mutag_processor import mutagAnalysisProcessor
from mutag_calib.workflows.mutag_oneMuAK8_processor import mutagAnalysisOneMuonInAK8Processor
from mutag_calib.configs.fatjet_base.custom.functions import flavor_mask


class jetNtupleMixin:

    def fill_column_accumulators(self, variation):
        if variation != "nominal":
            return
        opts = self.cfg.workflow_options
        fatjets = self.events.FatJetGood
        njet = ak.num(fatjets)

        # Jet flavor code: 0 = light, 1 = c, 2 = cc, 3 = b, 4 = bb (-1 in data)
        keep = ak.ones_like(fatjets.pt, dtype=bool)
        flavor = ak.values_astype(ak.zeros_like(fatjets.pt) - 1, np.int8)
        if self._isMC:
            for code, f in enumerate(["l", "c", "cc", "b", "bb"]):
                flavor = ak.where(flavor_mask(self.events, {"flavor": f}), np.int8(code), flavor)
            if opts.get("ntuple_flavors"):
                keep = ak.zeros_like(fatjets.pt, dtype=bool)
                for f in opts["ntuple_flavors"]:
                    keep = keep | flavor_mask(self.events, {"flavor": f})

        # Per-jet weight of the 3D (pt, eta, tau21) reweighting (QCD only, 1 otherwise)
        if self._sample in ["QCD_MuEnriched", "QCD_Madgraph"]:
            weight_3d = self.weight_3d["all"]["nominal"]
        else:
            weight_3d = ak.ones_like(fatjets.pt)

        out = self.output["columns"].setdefault(self._sample, {}).setdefault(self._dataset, {})
        for category in self._categories.categories:
            mask = self._categories.get_mask(category)
            if mask.ndim == 1:
                mask = ak.broadcast_arrays(mask, fatjets.pt)[0]
            mask = mask & keep
            # Per-event weight broadcast to the jets
            w_event = self.weights_manager.get_weight(category) if self._isMC else np.ones(len(self.events))
            w_event = ak.unflatten(np.repeat(np.asarray(w_event), ak.to_numpy(njet)), njet)

            cols = {
                "weight": w_event * weight_3d,
                "weight_event": w_event,
                "weight_ptetatau21": weight_3d,
                "flavor": flavor,
                "event": ak.broadcast_arrays(self.events.event, fatjets.pt)[0],
            }
            for name in opts["ntuple_columns"]:
                cols[name] = fatjets[name]
            out[category] = {"nominal": {
                name: column_accumulator(ak.to_numpy(ak.flatten(arr[mask]), allow_missing=False))
                for name, arr in cols.items()
            }}


class signalNtupleProcessor(jetNtupleMixin, mutagAnalysisProcessor):
    '''Signal jets: no muon-tagging requirement on the AK8 jets.'''


class proxyNtupleProcessor(jetNtupleMixin, mutagAnalysisOneMuonInAK8Processor):
    '''Proxy jets: AK8 jets with at least one matched muon, as in the calibration.'''
