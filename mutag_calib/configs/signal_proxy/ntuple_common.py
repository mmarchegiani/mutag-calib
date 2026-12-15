# Common definitions of the configs dumping the per-jet ntuples for the signal vs. proxy classifier
# (ntuple_signal_HHbbbb_2024.py and ntuple_proxy_HHbbbb_2024.py).

# FatJetGood fields saved in the ntuples.
NTUPLE_COLUMNS = [
    # Classifier inputs
    "pt", "eta", "msoftdrop", "tau21", "tau31", "subjet1_mass", "subjet2_mass",
    "ptrel_leadmuon", "nMuonGoodMatchedToFatJetGood",
    # Spectators
    "phi", "mass", "msoftdrop_raw", "pos", "nSVMatchedToFatJetGood", "logsumcorrSVmass",
    "globalParT3_XbbVsQCD", "hadronFlavour", "nBHadrons", "nCHadrons",
]
