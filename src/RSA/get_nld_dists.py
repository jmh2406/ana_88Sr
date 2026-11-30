#!/usr/bin/env python

import pickle 
from src.common.config import ProjectPaths_88Sr as PP
from src.common.runs import runs
from src.common.misc import UArrayWrapper, compute_hdi
from src.RSA.R_interp import get_nld_from_r_mc 
from scipy.stats import gaussian_kde
import numpy as np
import matplotlib.pyplot as plt
from scipy.interpolate import interp1d


ana_dir = PP.ANA_DIR


color_list= ['blue', 'red', 'purple', 'green']


with open(f'{ana_dir}/gen/SA/Results/RSA_exp_results_new_oct.pkl', 'rb') as f:
    exp_results = pickle.load(f)

with open(f'{ana_dir}/gen/PACS/Results/el_and_inel_cs_new_oct.pkl', 'rb') as f:
    cs_dict = pickle.load(f)





def calc_dists(alpha: float):

    nld_tot = {}
    nld_tot_m1 = {}
    for beam, beamdict in exp_results.items():
        nld_dist_beam, nld_beam, nld_upper_beam, nld_lower_beam = [], [], [], []
        nld_dist_beam_m1, nld_beam_m1, nld_upper_beam_m1, nld_lower_beam_m1 = [], [], [], []
        color_beam = []
        for run, rundict in beamdict.items():
            if runs[run]['absorber'] in [0, 1, 3, 5] and beam >=5:
                print(beam)
                        
                                    
                runnrs = np.array([i for i in runs.keys() 
                                        if ((runs[i]['ebeam'] == beam) 
                                        and (runs[i]['beamuse'] == True)
                                        and i not in [85])])

                cs_e1 = UArrayWrapper.weighted_mean(
                    UArrayWrapper.merge_list(
                    [np.sum([x for key, x in cs_dict[beam][run].items() if key== 'cs_e1']) for run in runnrs if run not in [188, 198]]
                    ))
                            
                cs_m1 = UArrayWrapper.weighted_mean(
                    UArrayWrapper.merge_list(
                    [np.sum([x for key, x in cs_dict[beam][run].items() if key== 'cs_m1']) for run in runnrs if run not in [188, 198]]
                    ))
                                
                b0 = UArrayWrapper.weighted_mean(
                    UArrayWrapper.merge_list(
                    [np.sum([x for key, x in cs_dict[beam][run].items() if key== 'b0']) for run in runnrs if run not in [188, 198]]
                    ))


                abs = runs[run]['absorber']
                c = color_list[[0, 1, 3, 5].index(runs[run]['absorber'])]
                color_beam.append(c)
                r_bar =  1 - ( 1- rundict['r_bar_e1']) * 1.12
                r_bar_m1 = 1 - ( 1- rundict['r_bar_m1']) * 1


                cs_inel = (b0.f ** -1) * (cs_e1.f + cs_m1.f)  - (cs_e1.f + cs_m1.f)


                cs_tot = UArrayWrapper(cs_e1 + cs_inel)


                # if beam >=  7.2: 
                #     alpha =  cs_e1.n / (cs_e1.n + cs_m1.n) # ratio of inelastic E1 to M1 
                #     beta = 1 - alpha 
            
                # else: 
                #     alpha = 1 
                #     beta = 1 - alpha 


                # alpha = 1
                beta = 1 - alpha 
                    
                try: 
                    nld_dist, nld, nld_lower, nld_upper = get_nld_from_r_mc(r_bar, 
                                runs[run]['absorber'],             
                                beam, 
                                cs = UArrayWrapper(cs_e1 + cs_inel * alpha ))
                    nld_dist_beam.append(nld_dist)
                    nld_beam.append(nld)
                    nld_lower_beam.append(nld_lower)
                    nld_upper_beam.append(nld_upper)



                    nld_dist_m1, nld_m1, nld_lower_m1, nld_upper_m1 = get_nld_from_r_mc(r_bar_m1, 
                                runs[run]['absorber'],             
                                beam, 
                                cs = UArrayWrapper(cs_m1 + cs_inel * beta  ))

                    nld_dist_beam_m1.append(nld_dist_m1)
                    nld_beam_m1.append(nld_m1)
                    nld_lower_beam_m1.append(nld_lower_m1)
                    nld_upper_beam_m1.append(nld_upper_m1)


                except: 
                    continue 


        linspa = np.arange(0, 2000, 1)


        if nld_beam != []:
            if len(nld_beam) == 1:
                cdf = np.cumsum(nld_dist(linspa)) * (linspa[1] - linspa[0])
                if cdf[-1] > 0:
                    cdf /= cdf[-1]

                median_val = np.interp(0.50, cdf, linspa)
                p16_val, p84_val = compute_hdi(linspa, nld_dist(linspa) / np.trapz(nld_dist(linspa), linspa))
                # p16_val    = np.interp(0.16, cdf, linspa)
                # p84_val    = np.interp(0.84, cdf, linspa)


                unc_up = p84_val - median_val
                unc_down = median_val - p16_val

                nld_tot[beam] = (nld_dist, nld_dist, median_val, unc_up, unc_down)
            else:
                nld_dist_tot = np.prod([i(linspa) for i in nld_dist_beam], axis = 0) 
                nld_dist_tot = nld_dist_tot / np.trapz(nld_dist_tot, linspa)
                
                cdf = np.cumsum(nld_dist_tot) * (linspa[1] - linspa[0])
                if cdf[-1] > 0:
                    cdf /= cdf[-1]

                median_val = np.interp(0.50, cdf, linspa)
                p16_val, p84_val = compute_hdi(linspa, nld_dist_tot / np.trapz(nld_dist_tot, linspa)) # np.interp(0.16, cdf, linspa)
                # p84_val    = np.interp(0.84, cdf, linspa)


                unc_up = p84_val - median_val
                unc_down = median_val - p16_val

                print(median_val, unc_up, unc_down)


                nld_tot[beam] = (nld_dist_beam, 
                            interp1d(linspa, nld_dist_tot), 
                            median_val, 
                            unc_up,
                            unc_down)
                
        if nld_beam_m1 != []:
            unc_up_m1 = np.array(nld_upper_beam_m1) - np.array(nld_beam_m1)
            unc_down_m1 = np.array(nld_beam_m1) - np.array(nld_lower_beam_m1)  
            if len(nld_beam_m1) == 1:

                cdf_m1 = np.cumsum(nld_dist_m1(linspa)) * (linspa[1] - linspa[0])
                if cdf_m1[-1] > 0:
                    cdf_m1 /= cdf_m1[-1]

                median_val_m1 = np.interp(0.50, cdf_m1, linspa)
                p16_val_m1, p84_val_m1 = compute_hdi(linspa, nld_dist_m1(linspa) / np.trapz(nld_dist_m1(linspa), linspa))
                # p16_val_m1    = np.interp(0.16, cdf_m1, linspa)
                # p84_val_m1    = np.interp(0.84, cdf_m1, linspa)
        
                unc_up_m1 = p84_val_m1 - median_val_m1
                unc_down_m1 = median_val_m1 - p16_val_m1


                nld_tot_m1[beam] = (nld_dist_m1, nld_dist_m1, median_val_m1, unc_up_m1, unc_down_m1)
            else:
                nld_dist_tot_m1 = np.prod([i(linspa) for i in nld_dist_beam_m1], axis = 0) 
                nld_dist_tot_m1 = nld_dist_tot_m1 / np.trapz(nld_dist_tot_m1, linspa)

                cdf_m1 = np.cumsum(nld_dist_tot_m1) * (linspa[1] - linspa[0])
                if cdf_m1[-1] > 0:
                    cdf_m1 /= cdf_m1[-1]

                median_val_m1 = np.interp(0.50, cdf_m1, linspa)
                p16_val_m1, p84_val_m1 = compute_hdi(linspa, nld_dist_tot_m1 / np.trapz(nld_dist_tot_m1, linspa))
                # p16_val_m1    = np.interp(0.16, cdf_m1, linspa)
                # p84_val_m1    = np.interp(0.84, cdf_m1, linspa)

                unc_up_combined_m1 = p84_val_m1 - median_val_m1
                unc_down_combined_m1 = median_val_m1 - p16_val_m1

                nld_tot_m1[beam] = (nld_dist_beam_m1, 
                            interp1d(linspa, nld_dist_tot_m1), 
                            median_val_m1, 
                            unc_up_combined_m1,
                            unc_down_combined_m1)

    results = [nld_tot, nld_tot_m1]


    # path = f'{ana_dir}/gen/SA/Results/nld_dists_m1_rat.pkl'
    path = f'{ana_dir}/gen/SA/Results/nld_dists_alpha{np.round(alpha, 2)}.pkl'
    with open(path, 'wb') as f:
        pickle.dump(results, f)

for alph in np.arange(0.3, 0.6, 0.1):
    print(np.round(alph, 2))
    calc_dists(alph)
