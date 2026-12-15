import sys

import collections
import numpy as np
import awkward as ak

from .deltar_matching import run_deltar_matching

def project(a, b):
    return a.dot(b)/b.dot(b) * b

def sv_matched_to_fatjet(events):
    '''This function returns the collection of SV matched to the fatjets.
    The output array has the same shape as the events.FatJetGood collection.
    '''
    return run_deltar_matching(events.FatJetGood, events.SV, radius=0.8)

# N.B.: In the following the logarithm of the mass-like variables is set to -5 as default value,
# when the corresponding mass value is 0. This way, the log(mass) histograms will be filled with
# -5 when the mass is 0. In any case, for the final fit only the range above -2.5 is considered.

def get_projmass(jet, sv, pos, log=True):

    if pos == 0:
        jet = jet[:,0]
    elif pos == 1:
        jet = ak.pad_none(jet,2)[:,1]
    else:
        raise Exception("Only the leading and subleading jets can be considered.")
    
    nsv = ak.count(sv.pt, axis=1)
    projmass = project(sv.p4.sum(), jet).mass

    if log:
        logprojmass = ak.where(nsv < 1, -5, np.log(projmass))
        return projmass, logprojmass
    else:
        return projmass

"""
def get_sv1mass(sv, log=True):

    nsv = ak.count(sv.pt, axis=1)
    sv1mass = ak.firsts(sv).mass

    if log:
        logsv1mass = ak.where(nsv < 1, -5, np.log(sv1mass))
        return sv1mass, logsv1mass
    else:
        return sv1mass
"""

def get_corrmass(sv):

    corrmass = np.sqrt(sv.p4.mass**2 + sv.p4.p**2 * np.sin(sv.pAngle)**2) + sv.p4.p * np.sin(sv.pAngle)

    return corrmass

def get_sv1mass(sv, log=True):

    sv1mass = ak.firsts(sv.mass, axis=-1)[:,0]
    sv1mass = ak.where(ak.is_none(sv1mass), 0, sv1mass)

    if log:
        logsv1mass = np.where(sv1mass == 0, -5, np.log(sv1mass))
        return sv1mass, logsv1mass
    else:
        return sv1mass


#def get_sumcorrmass(sv, log=True):
def get_sumcorrmass(sv, log=True):

    sumcorrmass = sv.p4.sum().mass

    if log:
        logsumcorrmass = np.log(sumcorrmass)
        return sumcorrmass, logsumcorrmass
    else:
        return sumcorrmass


# ----------------------------------------------------------------------------------------------
# SVs matched to the soft-drop subjets (sfBDT inputs of arXiv:2510.10228).
# These functions are NOT called by the workflows: the mu-tagged calibration has no requirement
# on the SVs matched to the subjets and using them would change its selection.
# ----------------------------------------------------------------------------------------------
def _pairs(jet_quantity, sv_quantity):
    '''Broadcast a (event, fatjet) and a (event, sv) array to (event, fatjet, sv).'''
    return ak.unzip(ak.cartesian([jet_quantity, sv_quantity], nested=True))


def sv_matched_to_subjets(fatjets, subjets, sv, radius=0.4):
    '''Match one SV to each of the two soft-drop subjets of the AK8 jets.

    Each SV is assigned to the closest of the two subjets, if within `radius` of it. When more SVs
    are matched to the same subjet, the one with the highest pt is kept.

    `fatjets` is the (event, fatjet) collection, `subjets` the (event, subjet) SubJet collection and
    `sv` the (event, sv) SV collection. Returns two option-type (event, fatjet) arrays of SV records
    (fields pt, eta, phi, mass, ntracks, dxySig, dR): the SV matched to the leading and to the
    subleading (in pt) subjet, None when no SV is matched (or the subjet is missing).
    '''
    from .subjets import get_subjets

    sj1, sj2 = get_subjets(fatjets, subjets)
    dr = []
    for sj in (sj1, sj2):
        # A missing subjet is moved far away, so that no SV is matched to it
        sj_eta, sv_eta = _pairs(ak.fill_none(sj.eta, 999.0), sv.eta)
        sj_phi, sv_phi = _pairs(ak.fill_none(sj.phi, 0.0), sv.phi)
        dphi = (sj_phi - sv_phi + np.pi) % (2 * np.pi) - np.pi
        dr.append(np.sqrt((sj_eta - sv_eta) ** 2 + dphi**2))
    dr1, dr2 = dr

    fields = {f: _pairs(fatjets.pt, sv[f])[1] for f in ["pt", "eta", "phi", "mass", "ntracks", "dxySig"]}
    matched = []
    for dr_this, mask in ((dr1, (dr1 < radius) & (dr1 <= dr2)), (dr2, (dr2 < radius) & (dr2 < dr1))):
        sv_sj = ak.zip({**fields, "dR": dr_this})[mask]
        best = ak.argmax(sv_sj.pt, axis=2, keepdims=True)
        matched.append(ak.firsts(sv_sj[best], axis=2))
    return matched[0], matched[1]


def get_sv_pt_matched_to_subjets(fatjets, subjets, sv, radius=0.4, fill_value=0.0):
    '''pt of the SVs matched to the leading and subleading (in pt) soft-drop subjets of each AK8 jet.
    Returns two (event, fatjet) arrays, with `fill_value` for the subjets without a matched SV.'''
    sv1, sv2 = sv_matched_to_subjets(fatjets, subjets, sv, radius=radius)
    return ak.fill_none(sv1.pt, fill_value), ak.fill_none(sv2.pt, fill_value)


def get_ntracks_sv_matched_to_subjets(fatjets, subjets, sv, radius=0.4):
    '''Total number of tracks associated with the two SVs matched to the soft-drop subjets of each
    AK8 jet. A subjet without a matched SV contributes 0 tracks. Returns a (event, fatjet) array.'''
    sv1, sv2 = sv_matched_to_subjets(fatjets, subjets, sv, radius=radius)
    return ak.fill_none(sv1.ntracks, 0) + ak.fill_none(sv2.ntracks, 0)
