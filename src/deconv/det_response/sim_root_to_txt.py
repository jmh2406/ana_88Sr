#!/usr/bin/env python3
# This python scripts takes the root files of each energy setting for a detector and determines the resulting efficiency curve from it 
import re
import sys
import uproot 
import numpy as np 
import matplotlib.pyplot as plt
import uncertainties.unumpy as unp
from hist import Hist 
from src.common.config import ProjectPaths_88Sr as PP
from src.common.misc import UArrayWrapper



ana_dir = PP.ANA_DIR


from src.common.geant_dets import geant_dets


deconv_dir = f"{ana_dir}/gen/deconv"


class sim_data: 
    def __init__(self, cascade: str, simulname: str, energy: int):
        sim_dir = f"{deconv_dir}/det_response/{cascade}/sim_{simulname}"
        sim_path = f"{sim_dir}/{cascade}_root/sim_{cascade}_{simulname}_{energy}keV.root"


        self.fep_cnts = []
        self.spec = {}

        with uproot.open(sim_path) as f:
            tree = f["edep;1"] 

            det_data = tree.arrays(filter_name="det*", library="np")

    
            for det, vals in det_data.items():
                self.fep_cnts.append(len(vals[vals > energy/1000 - 0.001]))
                num = int(re.search(r'\d+$', det).group())
                if num < len(geant_dets):
                    self.spec[geant_dets[num]] = vals

        self.fep_cnts_unc = np.sqrt(self.fep_cnts)
        self.fep = unp.uarray(self.fep_cnts, self.fep_cnts_unc)

        
                


def save_sim_specs_det(cascade: str, simulname: str, energy: int) -> None: 
    sim_dir = f"{deconv_dir}/det_response/{cascade}/sim_{simulname}"

    res = sim_data(cascade, simulname, energy)

    for dets in geant_dets:
        a = Hist.new.Reg(int(energy/10), 0, energy).Double()
        a.fill((res.spec[dets] * 1000)[res.spec[dets] * 1000 > 0.1])
        np.savetxt(f'{sim_dir}/{cascade}_txt/sim_{cascade}_{simulname}_{energy}keV_{dets}.txt', a.values())


if __name__ == "__main__":
    if len(sys.argv) != 4:
        print("Usage: save_sim_specs_det.py <cascade> <simulname> <energy>")
        sys.exit(1)

    cascade = str(sys.argv[1])
    simulname = str(sys.argv[2])
    energy = int(sys.argv[3])

    save_sim_specs_det(cascade, simulname, energy)