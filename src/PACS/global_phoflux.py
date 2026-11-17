from src.common.config import ProjectPaths_88Sr as PP
from src.common.xfl_parser import Fit
from src.common.runs import runs 
from src.common.misc import UArrayWrapper, get_lt
from src.deconv.BinDInG.src.projects.Sulfur_test.deconv_params import deconv_params
from src.PACS.phoflux_fit_dict import phoflux_fit_dict
from src.PACS.sun_phoflux import sun_model
from src.PACS.sr88_states import data as sr88_states
from scipy.optimize import curve_fit
import matplotlib.pyplot as plt 
import numpy as np


ana_dir = PP.ANA_DIR 
eff_dir = f'{ana_dir}/gen/calibrations/eff_cal_files/'
effcal_3 = np.loadtxt(f'{eff_dir}/effcal_3.txt')
fit_dir_511 = f'{ana_dir}/fits/fits_511' 
fit_dir_phoflux = f'{ana_dir}/fits/fits_phoflux'
colorlist = ['red', 'blue', 'green', 'purple', 'orange', 'magenta', 'indigo', 'lime' ]
par = [ -533.4380304374977, 337.9327532576181]


def fivelevens_func(x, a, b): 
    # return (np.log(a * x) + b) * c
    return a + np.sqrt(b * x)


runlist = [131, 132, 138, 141, 143, 145, 177,
           179, 182, 184, 186, 188  ]


class phoflux:
    def __init__(self, runnr = None):
        
        self.linspas = []
        self.runs = []
        self.models = []
        self.sum_phoflux = []

        self.glob_scal = UArrayWrapper(0.014581802278737283, 0.0003779728519665719) # UArrayWrapper(7.93780069e-09, 3.36556184e-10) # TODO change it to automatic determination of scaling factor 


        # self.linspa = np.arange(4000, 12000, 1)
        if runnr == None: 
            fit_dict = phoflux_fit_dict.items()
        else:
            fit_dict = {runnr : phoflux_fit_dict[runnr]}.items()

        
        for run, runparams in fit_dict:
                self.linspa = np.arange(deconv_params[run]['low'], deconv_params[run]['high'], 10)

                self.linspas.append(self.linspa)
                self.runs.append(run)
                pho_model = sun_model(self.linspa, *runparams, n_samples=500000)


                if run >= 93:
                    counts_511 = (Fit(f'{fit_dir_511}/fits_511_run{run:04d}.xfl').vol / (get_lt(run, '1') + get_lt(run, '3')) + 
                                Fit(f'{fit_dir_511}/fits_511_run{run:04d}_L5.xfl').vol / get_lt(run, 'L5') + 
                                Fit(f'{fit_dir_511}/fits_511_run{run:04d}_L7.xfl').vol / get_lt(run, 'L7')) 
                else:
                    counts_511 = (Fit(f'{fit_dir_511}/fits_511_run{run:04d}_L5.xfl').vol  / get_lt(run, 'L5') + 
                                Fit(f'{fit_dir_511}/fits_511_run{run:04d}_L7.xfl').vol / get_lt(run, 'L7')) 
                        

                pho_model_scaled = pho_model * counts_511.f / fivelevens_func(self.linspa, *par) 
                self.mask_tenpercent = np.where(pho_model >= np.max(pho_model) * 0.1)
                self.models.append(pho_model)
                self.sum_phoflux.append(UArrayWrapper(np.sum(
                     pho_model_scaled[self.mask_tenpercent] * np.diff(self.linspa)[0] * self.glob_scal.f)
                ))


    def plot_and_det_scaling(self )->None:
             
        plt.figure(figsize=(15,5))
        state_tot_list, pho_tot_model_list, pho_tot_list = [], [], []
        for idx in range(len(self.models)):
            # print(deconv_params[a.runs[idx]]['beam'])
            if self.runs[idx] >= 93:
                counts_511 = (Fit(f'{fit_dir_511}/fits_511_run{self.runs[idx]:04d}.xfl').vol / (get_lt(self.runs[idx], '1') + get_lt(self.runs[idx], '3')) + 
                            Fit(f'{fit_dir_511}/fits_511_run{self.runs[idx]:04d}_L5.xfl').vol / get_lt(self.runs[idx], 'L5') + 
                            Fit(f'{fit_dir_511}/fits_511_run{self.runs[idx]:04d}_L7.xfl').vol / get_lt(self.runs[idx], 'L7')) 
            else:
                counts_511 = (Fit(f'{fit_dir_511}/fits_511_run{self.runs[idx]:04d}_L5.xfl').vol / get_lt(self.runs[idx], 'L5') + 
                            Fit(f'{fit_dir_511}/fits_511_run{self.runs[idx]:04d}_L7.xfl').vol / get_lt(self.runs[idx], 'L7')) 
                    
            if self.runs[idx] in runlist:
                fit_inst_pho = Fit(f'{fit_dir_phoflux}/fits_run{self.runs[idx]:04d}_3.xfl')
                state_list, pho_list, pho_model_list = [], [], []
                for idx_state, state in enumerate(fit_inst_pho.lit.n):
                    state = int(state)
                    try:
                        cs = UArrayWrapper(sr88_states[state]['cross_section_eV_b'], 
                                        sr88_states[state]['cross_section_unc_eV_b'])
                    except: 
                        continue
                            
                    # print(a.runs[idx])
                    # print(state, cs.f)

             
        
                        
                    state_tot_list.append(state)
                    pho_tot_list.append(
                        fit_inst_pho.vol.f[idx_state] / (effcal_3[state] * cs.f * 1.5 * get_lt(self.runs[idx], '3')))
                    pho_tot_model_list.append(
                        self.models[idx][np.where(self.linspas[idx] == np.round(state, -1))] * counts_511.n / fivelevens_func(self.linspas[idx][np.where(self.linspas[idx] == np.round(state, -1))], *par)
                    )          

                        
                    state_list.append(state)
                    pho_list.append(
                        fit_inst_pho.vol.f[idx_state] / (effcal_3[state] * cs.f * 1.5 * get_lt(self.runs[idx], '3')))
                    pho_model_list.append(
                        self.models[idx][np.where(self.linspas[idx] == np.round(state, -1))] * counts_511.n / fivelevens_func(self.linspas[idx][np.where(self.linspas[idx] == np.round(state, -1))], *par)
                    )


                pho_list = UArrayWrapper(pho_list)

                plt.errorbar(state_list, pho_list.n, yerr = pho_list.s, 
                            capsize = 6, 
                            marker = '.', 
                            color = colorlist[-idx%len(colorlist)],
                            ls = '')
                

            beamshape_scaled = UArrayWrapper(self.models[idx] * counts_511.f / fivelevens_func(self.linspas[idx], *par) )  
        
            try:
                plt.plot(self.linspas[idx], beamshape_scaled.n * self.glob_scal.n, color = colorlist[-idx%len(colorlist)])
            except:
                pass

        state_tot_list, pho_tot_model_list, pho_tot_list = (state_tot_list, 
                                                            np.concatenate(pho_tot_model_list), 
                                                            UArrayWrapper(pho_tot_list))

        def glob_scal(x, scal):
            return pho_tot_model_list * scal


        scal, dscal = curve_fit(glob_scal, state_tot_list, pho_tot_list.n, sigma = pho_tot_list.s)


        print(scal, np.sqrt(dscal))
                
                