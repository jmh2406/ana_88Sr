#!/usr/bin/env python3 
#########
import uproot
import numpy as np
import sys 
import os 
import glob
from src.common.config import ProjectPaths_88Sr as PP

ana_dir = PP.ANA_DIR
out_dir = f"{ana_dir}/gen/specs/specs_txt_cal/"

from src.common.setup import get_setup, detectors

bin_width = 1 # if you want to change the binning adjust the channel bin width. 
binse = np.arange(0, 20000 + bin_width, bin_width) 


class run: 
    def __init__(self, path):
        self.run = path[-14:-10]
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

        self.energy_cal = np.zeros(len(self.energy))

        for adc in detectors:
            for ch in detectors[adc]:
                idx_leaf = (self.ch == ch) & (self.adc == adc)
                cal_params = np.array(detectors[adc][ch]['Cal'])

        
                if len(cal_params) == 4:
                    cal0, cal1, cal2, cal3 = cal_params
                    self.energy_cal[idx_leaf] = cal0 + (self.energy[idx_leaf]+ 0.5) * cal1 + ((self.energy[idx_leaf]+0.5) ** 2) * cal2 / (detectors[adc][ch]['bindwidth']**2) + ((self.energy[idx_leaf]+0.5) ** 3) * cal3 / (detectors[adc][ch]['bindwidth']**3)
                elif len(cal_params) == 3:
                    cal0, cal1, cal2 = cal_params
                    self.energy_cal[idx_leaf] = cal0 + (self.energy[idx_leaf]+ 0.5) * cal1 / detectors[adc][ch]['bindwidth'] + ((self.energy[idx_leaf]+0.5) ** 2) * cal2 / (detectors[adc][ch]['bindwidth']**2)
                else:
                    cal1, cal2 = cal_params
                    self.energy_cal[idx_leaf] = (self.energy[idx_leaf] + 0.5) * cal2 / detectors[adc][ch]['bindwidth'] + cal1



    def get_spec_cal_subrun(self, adc, ch): 
        sel = (self.adc == adc) & (self.ch == ch)
        en = (self.energy_cal[sel] + np.random.uniform(0, 1, size=(np.sum(sel),))) 
        
        arr, bin_edg = np.histogram(en, bins = binse)

        return arr 

def process_subrun(input_dir, run_number,idx_subrun):
    subrun = run(f"{input_dir}/run_flt_{run_number}_{idx_subrun:04d}.root")

    if subrun.empty == True:
        return None

    subrun_array = [
        subrun.get_spec_cal_subrun(int(adc), int(ch))
        for adc, channels in detectors.items()
        for ch in channels
    ]
    return subrun_array

def get_spec_uncal_run(run_number):
    input_dir = f'{ana_dir}/../ana/rootfiles'
    output_dir = f'{out_dir}/run{run_number}' 
    os.makedirs(output_dir, exist_ok=True)

    pattern = os.path.join(input_dir, f"run_flt_{run_number}_*")

    files = glob.glob(pattern)

    file_count = int(len(files)/2)

    run_array = []
    for idx_subrun in range( file_count ):
        print(f"RUN: {run_number}, SUBRUN: {idx_subrun:04d}/{(file_count-1):04d}")
        
        subrun_array = process_subrun(input_dir, run_number, idx_subrun)

        if subrun_array is not None:
            run_array.append(subrun_array)


    run_array = np.array(run_array)
    final_file = np.sum(run_array, axis = 0)



    for adc in detectors:
        for ch in detectors[adc]:
            np.savetxt(f"{output_dir}/run_{run_number}_{get_setup(adc, ch, 'Type')}_{get_setup(adc, ch, 'Name')}.txt",final_file[get_setup(adc, ch, 'idx')])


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
