#!/usr/bin/env python

from src.common.runs import runs 
from src.PACS.global_phoflux import phoflux
from src.common.config import ProjectPaths_88Sr as PP 
from src.common.xfl_parser import Fit
from src.deconv.BinDInG.src.scripts.plot_binding_results import Plot_binding
from src.deconv.BinDInG.src.projects.Sulfur_test.setup import setup
from src.deconv.BinDInG.src.projects.Sulfur_test_GV.setup import setup as setup_GV

from src.common.misc import UArrayWrapper
from src.common.xfl_parser import Fit
import numpy as np
import matplotlib.pyplot as plt
import pickle

ana_dir = PP.ANA_DIR 
eff_dir = f'{ana_dir}/gen/calibrations/eff_cal_files'
eff_cal_1_3 = [np.loadtxt(f'{eff_dir}/effcal_1.txt'), 
                 np.loadtxt(f'{eff_dir}/effcal_3.txt')]
eff_cal_g1_g3 = [np.loadtxt(f'{eff_dir}/effcal_G1.txt'), 
                 np.loadtxt(f'{eff_dir}/effcal_G3.txt')]

eff_cal_l5_l7 = [np.loadtxt(f'{eff_dir}/effcal_L5.txt'), 
                 np.loadtxt(f'{eff_dir}/effcal_L7.txt')]
eff_cal_gl5_gl7 = [np.loadtxt(f'{eff_dir}/effcal_GL5.txt'), 
                 np.loadtxt(f'{eff_dir}/effcal_GL7.txt')]

fit_511_GV_dir = f'{ana_dir}/fits/fits_511_GV/'
fit_511_dir = f'{ana_dir}/fits/fits_511/'


rsa_dict = {}
for run, rundict in runs.items():
    if rundict['typ'] == 'beam':
        if rundict['beamuse'] and run not in []:# and runs[run]['absorber'] == 0 and runs[run]['ebeam'] == 9.63:
            flux_inst = phoflux(run)
            print(run, rundict['ebeam'], 'absorbers', rundict['absorber'])


            vol_511_e1 = Fit(f'{fit_511_dir}/fits_511_run{run:04d}_L7.xfl').vol
            vol_511_gv_e1 = Fit(f'{fit_511_GV_dir}/fits_511_run{run:04d}_GV_GL7.xfl').vol

            vol_511_m1 = Fit(f'{fit_511_dir}/fits_511_run{run:04d}_L5.xfl').vol
            vol_511_gv_m1 = Fit(f'{fit_511_GV_dir}/fits_511_run{run:04d}_GV_GL5.xfl').vol

            plot_inst = Plot_binding('Sulfur_test', run, 'bins')
            plot_inst_GV = Plot_binding('Sulfur_test_GV', run, 'bins')

            tenpercent_beam = ((plot_inst.steps >= min(flux_inst.linspa[flux_inst.mask_tenpercent])) & 
                               (plot_inst.steps <= max(flux_inst.linspa[flux_inst.mask_tenpercent])))
            
            eff_linspa = np.arange(0, len(eff_cal_l5_l7[0]), 10)
            eff_mask = np.where(
                (eff_linspa >= min(flux_inst.linspa[flux_inst.mask_tenpercent])) &
                (eff_linspa <= max(flux_inst.linspa[flux_inst.mask_tenpercent])) 
                
            )



            inc_e1 = np.sum(UArrayWrapper(plot_inst.post_nrf[3][0]).f[tenpercent_beam] * 
                np.diag(plot_inst.bind_inst.rema_dip[3][1][0].eval())[tenpercent_beam] * plot_inst.bind_inst.setup['eff_ratio'][3] / eff_cal_l5_l7[1][::10][eff_mask] )
            inc_m1 = np.sum(UArrayWrapper(plot_inst.post_nrf[2][0]).f[tenpercent_beam] * 
                np.diag(plot_inst.bind_inst.rema_dip[2][0][0].eval())[tenpercent_beam] * plot_inst.bind_inst.setup['eff_ratio'][2]  / eff_cal_l5_l7[0][::10][eff_mask] )

            inc_e1_GV = np.sum(UArrayWrapper(plot_inst_GV.post_nrf[3][0]).f[tenpercent_beam] * 
                np.diag(plot_inst_GV.bind_inst.rema_dip[3][1][0].eval())[tenpercent_beam] * plot_inst_GV.bind_inst.setup['eff_ratio'][3] / eff_cal_gl5_gl7[1][::10][eff_mask] )
            inc_m1_GV = np.sum(UArrayWrapper(plot_inst_GV.post_nrf[2][0]).f[tenpercent_beam] * 
                np.diag(plot_inst_GV.bind_inst.rema_dip[2][0][0].eval())[tenpercent_beam] * plot_inst_GV.bind_inst.setup['eff_ratio'][2]  / eff_cal_gl5_gl7[0][::10][eff_mask] )

            ebeam = plot_inst.bind_inst.ebeam / 1000
            if ebeam not in rsa_dict:
                rsa_dict[ebeam] = {}
            if run not in rsa_dict[ebeam]:
                rsa_dict[ebeam][run] = {}

            f_e1 =  (vol_511_gv_e1/ vol_511_e1) * (eff_cal_l5_l7[1][511] / eff_cal_gl5_gl7[1][511] ) 
            f_m1 =  (vol_511_gv_m1/ vol_511_m1) * (eff_cal_l5_l7[0][511] / eff_cal_gl5_gl7[0][511] ) 


            r_bar_e1 = 1 - (inc_e1_GV / (inc_e1* f_e1.f[0]))
            r_bar_m1 = 1 - (inc_m1_GV / (inc_m1* f_m1.f[0]))

            rsa_dict[ebeam][run]['r_bar_e1'] = r_bar_e1
            rsa_dict[ebeam][run]['r_bar_m1'] = r_bar_m1

with open(f'{ana_dir}/gen/SA/Results/RSA_exp_results.pkl', 'wb') as f:
    pickle.dump(rsa_dict, f)



for beam, beamdict in rsa_dict.items():
    rsa_e1_list, rsa_m1_list = [], []
    absorber_list_beam = []

    for run, rundict in beamdict.items():
        rsa_e1_list.append(rundict['r_bar_e1'] )
        rsa_m1_list.append(rundict['r_bar_m1'] )
        
        absorber_list_beam.append(runs[run]['absorber'])

    with open(f'{ana_dir}/gen/SA/Results/RSA_exp_results_{beam}MeV.pkl', 'wb') as f:
        pickle.dump([absorber_list_beam, UArrayWrapper.merge_list(rsa_e1_list), UArrayWrapper.merge_list(rsa_m1_list)], f)
            
        
