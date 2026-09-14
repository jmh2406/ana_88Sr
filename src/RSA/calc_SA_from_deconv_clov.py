#!/usr/bin/env python

from src.common.runs import runs 
from src.PACS.global_phoflux import phoflux
from src.common.config import ProjectPaths_88Sr as PP 
from src.common.xfl_parser import Fit
from src.deconv.BinDInG.src.scripts.plot_binding_results import Plot_binding
from src.deconv.BinDInG.src.projects.Sulfur_test.setup import setup
from src.deconv.BinDInG.src.projects.Sulfur_test_GV.setup import setup as setup_GV

from src.common.misc import UArrayWrapper, axis_ticks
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

eff_cal_l5_l7 = [np.loadtxt(f'{eff_dir}/effcal_L5.txt') , 
                 np.loadtxt(f'{eff_dir}/effcal_L7.txt')]
eff_cal_gl5_gl7 = [np.loadtxt(f'{eff_dir}/effcal_GL5.txt'), 
                 np.loadtxt(f'{eff_dir}/effcal_GL7.txt')]

eff_cal_gl5_gl7_alt = [np.loadtxt(f'{eff_dir}/effcal_GL5.txt'), 
                 np.loadtxt(f'{eff_dir}/effcal_GL7_alt.txt')]


fit_511_GV_dir = f'{ana_dir}/fits/fits_511_GV/'
fit_511_dir = f'{ana_dir}/fits/fits_511/'


rsa_dict = {}
plt.figure(figsize=(15,10))
for run, rundict in runs.items():
    if rundict['typ'] == 'beam' and rundict['beamuse'] == True:
        if run >=93:
            flux_inst = phoflux(run)
            print(run, rundict['ebeam'], 'absorbers', rundict['absorber'])


            vol_511_e1 = Fit(f'{fit_511_dir}/fits_511_run{run:04d}_L7.xfl').vol
            vol_511_gv_e1 = Fit(f'{fit_511_GV_dir}/fits_511_run{run:04d}_GV_GL7.xfl').vol

            vol_511_m1 = Fit(f'{fit_511_dir}/fits_511_run{run:04d}_L5.xfl').vol
            vol_511_gv_m1 = Fit(f'{fit_511_GV_dir}/fits_511_run{run:04d}_GV_GL5.xfl').vol
            # vol_511 = Fit(f'{fit_511_dir}/fits_511_run{run:04d}_L7.xfl').vol
            # vol_511_gv = Fit(f'{fit_511_GV_dir}/fits_511_run{run:04d}_GV_GL7.xfl').vol



            plot_inst = Plot_binding('Sulfur_test', run, 'bins')
            plot_inst_GV = Plot_binding('Sulfur_test_GV', run, 'bins')

            tenpercent_beam = ((plot_inst.steps >= min(flux_inst.linspa[flux_inst.mask_tenpercent])) & 
                               (plot_inst.steps <= max(flux_inst.linspa[flux_inst.mask_tenpercent])))
            


            eff_linspa = np.arange(0, len(eff_cal_l5_l7[0]), 10)
            eff_mask = np.where(
                (eff_linspa >= min(flux_inst.linspa[flux_inst.mask_tenpercent])) &
                (eff_linspa <= max(flux_inst.linspa[flux_inst.mask_tenpercent])) 
                
            )


            # Calculate elastic scattering cross section 
            inc_e1 = np.sum(UArrayWrapper(plot_inst.post_nrf[1][0]).f[tenpercent_beam] * 
                np.diag(plot_inst.bind_inst.rema_dip[1][1][0].eval())[tenpercent_beam] * setup['eff_ratio'][1] / eff_cal_1_3[1][::10][eff_mask] )
            inc_m1 = np.sum(UArrayWrapper(plot_inst.post_nrf[0][0]).f[tenpercent_beam] * 
                np.diag(plot_inst.bind_inst.rema_dip[0][0][0].eval())[tenpercent_beam] * setup['eff_ratio'][0]  / eff_cal_1_3[0][::10][eff_mask] )

            inc_e1_GV = np.sum(UArrayWrapper(plot_inst_GV.post_nrf[1][0]).f[tenpercent_beam] * 
                np.diag(plot_inst_GV.bind_inst.rema_dip[1][1][0].eval())[tenpercent_beam] * setup_GV['eff_ratio'][1] / eff_cal_g1_g3[1][::10][eff_mask] )
            inc_m1_GV = np.sum(UArrayWrapper(plot_inst_GV.post_nrf[0][0]).f[tenpercent_beam] * 
                np.diag(plot_inst_GV.bind_inst.rema_dip[0][0][0].eval())[tenpercent_beam] * setup_GV['eff_ratio'][0]  / eff_cal_g1_g3[0][::10][eff_mask] )

            ebeam = plot_inst.bind_inst.ebeam / 1000
            if ebeam not in rsa_dict:
                rsa_dict[ebeam] = {}
            if run not in rsa_dict[ebeam]:
                rsa_dict[ebeam][run] = {}



            f_e1 =  (vol_511_gv_e1/ vol_511_e1) * (eff_cal_l5_l7[1][511] / eff_cal_gl5_gl7[1][511] ) *(4 / 1.55)#* live
            f_m1 =  (vol_511_gv_m1/ vol_511_m1) * (eff_cal_l5_l7[0][511] / eff_cal_gl5_gl7[0][511] ) * (4 / 1.55)


            r_bar_e1 = 1 - (inc_e1_GV / (inc_e1* f_e1.f[0]))
            r_bar_m1 = 1 - (inc_m1_GV / (inc_m1* f_m1.f[0]))


            rsa_dict[ebeam][run]['r_bar_e1'] = r_bar_e1
            rsa_dict[ebeam][run]['r_bar_m1'] = r_bar_m1




with open(f'{ana_dir}/gen/SA/Results/RSA_exp_results_clov.pkl', 'wb') as f:
    pickle.dump(rsa_dict, f)