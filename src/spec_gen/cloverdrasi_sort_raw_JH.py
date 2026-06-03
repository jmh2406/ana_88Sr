#!/usr/bin/env python3

import uproot
import numpy as np
import sys 
import os 
import glob
from hist import Hist 
from src.common.config import ProjectPaths_88Sr as PP

ana_dir = PP.ANA_DIR
out_dir = f"{ana_dir}/gen/specs/specs_txt_raw/"

from src.common.setup import get_setup, detectors


class run: 
    def __init__(self, path):
        self.run = path[-14:10]
        self.subrun = path[-9:-5]

        batch_all= []
        for batch_i in uproot.iterate(path, filter_name="/ADC_(ADC|CH|ENERGY|BASELINE|)v/", library="np"):
                batch_i = {k: np.concatenate(v) for k, v in batch_i.items()}
                batch_all.append(batch_i)

        batch_all = [j for j in batch_all if j is not None]
            
        if batch_all != []:
            batch = {k: np.concatenate([b[k] for b in batch_all]) for k in batch_all[0]}
        else: 
            print(f"Skipping empty file: {path}")
            self.empty = True
            return

        self.empty = False

        self.adc_addr = batch["ADC_ADCv"]
        self.ch = batch["ADC_CHv"]
        self.ampl = batch["ADC_ENERGYv"]
        self.base = batch["ADC_BASELINEv"]
        self.energy = batch["ADC_ENERGYv"] - batch["ADC_BASELINEv"]

        idx_adc = np.vectorize({112: 0, 96: 1, 64: 2}.get)
        self.adc = idx_adc(self.adc_addr)



    def get_ens_uncal_subrun(self, adc, ch): 
        sel = (self.adc == adc) & (self.ch == ch)
        en = self.energy[sel] + np.random.uniform(0, 1, size=(np.sum(sel),))

        return en 

hist_array = []
for adc in detectors:
    for ch in detectors[adc]:
            hist_array.append(Hist.new.Reg(int(detectors[adc][ch]['binmax'] / detectors[adc][ch]['bindwidth']), 0, detectors[adc][ch]['binmax']).Double())





def hits_subrun(input_dir, run_number,idx_subrun):
    subrun = run(f"{input_dir}/run_flt_{run_number}_{idx_subrun:04d}.root")
    
    if subrun.empty == True:
        return None

    for adc in detectors:
        for ch in detectors[adc]:
            en = subrun.get_ens_uncal_subrun(adc, ch)
            hist_array[get_setup(adc, ch, 'idx')].fill(en)






def get_spec_uncal_run(run_number):
    input_dir = f'{ana_dir}/../ana/rootfiles'
    output_dir = f'{out_dir}/run{run_number}' 
    os.makedirs(output_dir, exist_ok=True)

    pattern = os.path.join(input_dir, f"run_flt_{run_number}_*")

    files = glob.glob(pattern)

    file_count = int(len(files)/2)

    for idx_subrun in range( file_count):
        print(f"RUN: {run_number}, SUBRUN: {idx_subrun:04d}/{(file_count-1):04d}")
        
        subrun_array = hits_subrun(input_dir, run_number, idx_subrun)



    for adc in detectors:
        for ch in detectors[adc]:
            np.savetxt(f"{output_dir}/run_{run_number}_{get_setup(adc, ch, 'Type')}_{get_setup(adc, ch, 'Name')}.txt", 
                       hist_array[get_setup(adc, ch, 'idx')])


if __name__ == "__main__":
    if len(sys.argv) == 3:
        min_num = sys.argv[1]
        max_num = sys.argv[2]
        runs = np.arange(int(min_num), int(max_num) + 1, 1).astype(int)
        for j in runs:
            get_spec_uncal_run(f"{j:04d}")
    elif len(sys.argv) == 2:
        min_num = int(sys.argv[1])
        get_spec_uncal_run(f"{min_num:04d}")
    else:
        print('YOU FOOL! Check the usage of this executable in the top rows of the code!')
