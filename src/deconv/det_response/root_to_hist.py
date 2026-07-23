#!/usr/bin/env python

import numpy as np
import matplotlib.pyplot as plt
import ROOT
import uproot
import sys
from src.common.config import ProjectPaths_88Sr as PP

ana_dir = PP.ANA_DIR

resp_dir = f'{ana_dir}/gen/deconv/det_response'

def sim_to_hist_en(cascade: str, simname: str, energy: int ) -> None:
    print(f'Creating a histogram root file for {energy} keV simulation...')
    sim_dir = f'{resp_dir}/{cascade}/sim_{simname}'
    sim_file = f'{sim_dir}/{cascade}_root/sim_{cascade}_{simname}_{energy}keV.root'


    raw_hists = {}

    with uproot.open(sim_file) as infile:

        for key_tree, tree in infile.items():
            
            det_data = tree.arrays(filter_name="det*", library="np")

            for det, vals in det_data.items():
                if len(vals) != 0:
                    if det not in raw_hists:
                        raw_hists[det] = vals
                    else:
                        raw_hists[det] = np.concatenate([raw_hists[det], vals])


    outfile = ROOT.TFile(f'{sim_dir}/{cascade}_root_hist/sim_{cascade}_{simname}_{energy}keV_hists.root', "RECREATE")

    # Tree + Container für Histogramme
    hist_tree = ROOT.TTree("histogramme", "Histograms of detectors")
    hist_array = ROOT.TObjArray()  # Container für TH1D

    for key, val in raw_hists.items():
        histograms = ROOT.TH1D(key, key, 12000, 0, 12000)
        for v in val:
            histograms.Fill(v * 1000 + 1e-6) # keV to MeV

        histograms.Write()

    outfile.Close()

def sim_to_hist(cascade: str, simname: str) -> None:
    # for en in range(2000, 10200, 200):
    for en in range(2000, 12200, 200):
        if en not in [1400, 2800, 3400, 5600, 6200, 6600, 6800]:
            sim_to_hist_en(cascade, simname, en)

if __name__ == "__main__":
    # Optional: cascade und simname von der Kommandozeile übernehmen
    if len(sys.argv) >= 3:
        cascade = sys.argv[1]
        simname = sys.argv[2]
        sim_to_hist(cascade, simname)
    else:
        print('Please give the corresponding cascade and simulation ID')
                    
