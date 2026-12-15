"""Observables built from the soft-drop subjets and the N-subjettiness of the AK8 jets."""
import awkward as ak


def get_subjets(fatjets, subjets):
    '''Leading and subleading (in pt) soft-drop subjets of each AK8 jet.

    `fatjets` is the (event, fatjet) collection with the `subJetIdx1`/`subJetIdx2` branches and
    `subjets` the (event, subjet) SubJet collection of the same events.
    Returns two option-type (event, fatjet) arrays: a subjet is None when the AK8 jet does not have it
    (index -1), e.g. the subleading subjet of a jet with a single soft-drop subjet.
    '''
    idx1, idx2 = fatjets.subJetIdx1, fatjets.subJetIdx2
    sj_a = subjets[ak.mask(idx1, idx1 >= 0)]
    sj_b = subjets[ak.mask(idx2, idx2 >= 0)]
    # Order the two subjets by pt (a missing subjet always goes second)
    swap = ak.fill_none(sj_b.pt, -1.0) > ak.fill_none(sj_a.pt, -1.0)
    sj1 = ak.where(swap, sj_b, sj_a)
    sj2 = ak.where(swap, sj_a, sj_b)
    return sj1, sj2


def get_subjet_masses(fatjets, subjets, fill_value=0.0):
    '''Masses of the leading and subleading (in pt) soft-drop subjets of each AK8 jet.
    The mass of a missing subjet is set to `fill_value`.'''
    sj1, sj2 = get_subjets(fatjets, subjets)
    return ak.fill_none(sj1.mass, fill_value), ak.fill_none(sj2.mass, fill_value)


def get_tau_ratio(fatjets, num, den):
    '''N-subjettiness ratio tau_num / tau_den (e.g. num=2, den=1 for tau21) of each AK8 jet,
    set to +inf for the jets with tau_den = 0.'''
    tau_num, tau_den = fatjets[f"tau{num}"], fatjets[f"tau{den}"]
    return ak.where(tau_den > 0, tau_num / tau_den, float("inf"))
