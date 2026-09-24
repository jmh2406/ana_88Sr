from src.common.runs import runs
from src.common.config import ProjectPaths_88Sr as PP
from src.common.misc import UArrayWrapper, asymmetric_weighted_average
from src.RSA.R_interp import get_nld_from_r, nld_grid
import numpy as np 
import pickle 

ana_dir = PP.ANA_DIR


with open(f'{ana_dir}/gen/SA/Results/RSA_exp_results.pkl', 'rb') as f:
    exp_results = pickle.load(f)

with open(f'{ana_dir}/gen/PACS/Results/el_and_inel_cs.pkl', 'rb') as f:
    cs_dict = pickle.load(f)


def divide_asymmetric_lognormal(x, x_p, x_m, y, y_p, y_m):
    """
    Computes Z = X / Y for quantities with asymmetric uncertainties
    using the Log-Normal parameterization method.
    """
    tilde_x = np.sqrt((x + x_p) * (x - x_m))
    sig_log_x = 0.5 * np.log((x + x_p) / (x - x_m))
    
    tilde_y = np.sqrt((y + y_p) * (y - y_m))
    sig_log_y = 0.5 * np.log((y + y_p) / (y - y_m))
    
    tilde_z = tilde_x / tilde_y
    sig_log_z = np.hypot(sig_log_x, sig_log_y)
    
    z_central = tilde_z
    z_plus = tilde_z * (np.exp(sig_log_z) - 1.0)
    z_minus = tilde_z * (1.0 - np.exp(-sig_log_z))
    
    return z_central, z_plus, z_minus


def calc_nld_func(beam: float, alpha:float, get_unc: bool = False)-> tuple: 
    beamdict = exp_results[beam]

    nld_beam, nld_upper_beam, nld_lower_beam = [], [], []
    nld_beam_m1, nld_upper_beam_m1, nld_lower_beam_m1 = [], [], []
    for run, rundict in beamdict.items():
        if runs[run]['absorber'] in [0, 1, 3, 5] and beam >=5 and beam<=11:
                        
                                    
            runnrs = np.array([i for i in runs.keys() 
                                    if ((runs[i]['ebeam'] == beam) 
                                    and (runs[i]['beamuse'] == True)
                                    and i not in [85])])

            cs_e1 = UArrayWrapper.weighted_mean(
                    UArrayWrapper.merge_list(
                    [np.sum([x for key, x in cs_dict[beam][run].items() if key== 'cs_e1']) for run in runnrs]
                    ))
                        
            cs_m1 = UArrayWrapper.weighted_mean(
                    UArrayWrapper.merge_list(
                    [np.sum([x for key, x in cs_dict[beam][run].items() if key== 'cs_m1']) for run in runnrs]
                    ))
                            
            b0 = UArrayWrapper.weighted_mean(
                    UArrayWrapper.merge_list(
                    [np.sum([x for key, x in cs_dict[beam][run].items() if key== 'b0']) for run in runnrs]
                    ))
                


            r_bar = rundict['r_bar_e1'] - 0.04
            r_bar_m1 = rundict['r_bar_m1'] 



            cs_inel = (b0.f ** -1) * (cs_e1.f + cs_m1.f)  - (cs_e1.f + cs_m1.f)
            beta = 1 - alpha 
                    


                
            nld, nld_lower, nld_upper = get_nld_from_r(r_bar, 
                        runs[run]['absorber'],             
                        beam, 
                        cs = UArrayWrapper(cs_e1 + cs_inel * alpha ).n)

            nld_m1, nld_lower_m1, nld_upper_m1 = get_nld_from_r(r_bar_m1, 
                        runs[run]['absorber'],             
                        beam, 
                        cs = UArrayWrapper(cs_m1 + cs_inel * beta ).n)

            if nld != None:
                nld_beam.append(nld)
                nld_lower_beam.append(nld_lower)
                nld_upper_beam.append(nld_upper)

            if nld_m1 != None:
                nld_beam_m1.append(nld_m1)
                nld_lower_beam_m1.append(nld_lower_m1)
                nld_upper_beam_m1.append(nld_upper_m1)


    if nld_beam != [] and nld_beam_m1 != []:
        unc_up = np.array(nld_upper_beam) - np.array(nld_beam)
        unc_down = np.array(nld_beam) - np.array(nld_lower_beam)
        nld_e1 = asymmetric_weighted_average(nld_beam, unc_up, unc_down)

        unc_up_m1 = np.array(nld_upper_beam_m1) - np.array(nld_beam_m1)
        unc_down_m1 = np.array(nld_beam_m1) - np.array(nld_lower_beam_m1)  
        nld_m1 = asymmetric_weighted_average(nld_beam_m1, unc_up_m1, unc_down_m1)

        if get_unc:
            return divide_asymmetric_lognormal(*nld_e1, *nld_m1)
        else:
            return divide_asymmetric_lognormal(*nld_e1, *nld_m1)[0]

    else:
        return None

fit_func = lambda beam, a: calc_nld_func(beam, a, get_unc=False)


from scipy.optimize import root_scalar

def get_alpha_and_asymmetric_unc(beam: float):
    """
    Bestimmt alpha und dessen asymmetrische Unsicherheiten für eine Beam-Energie,
    indem die Nullstellen von Y(alpha) = 1 inkl. Fehlergrenzen bestimmt werden.
    """
    def target_central(a):
        val = calc_nld_func(beam, a, get_unc=False)
        return val - 1.0 if val is not None else np.nan

    def target_upper(a):
        val = calc_nld_func(beam, a, get_unc=True)
        if val != None:
            return (val[0] - val[2]) - 1.0 if val[0] is not None else np.nan


    def target_lower(a):
        val = calc_nld_func(beam, a, get_unc=True)
        if val != None:
            val 
            return (val[1] + val[0]) - 1.0 if val[0] is not None else np.nan


    if target_central(0.5) is np.nan:
        return None, None, None

    bracket = [-1, 1]

    # linspa = np.linspace(-1, 1, 10)
    # llot_vals = []
    # llot_lower = []
    # llot_upper = []

    # for l in linspa:
    #     if target_central(linspa) != np.nan:
    #         llot_vals.append(target_central(l))
    #         llot_lower.append(target_lower(l))
    #         llot_upper.append(target_upper(l))

    #     else:
    #         llot_vals.append(-1)
    #         llot_lower.append(target_lower(-1))
    #         llot_upper.append(target_upper(-1))

    # plt.plot(linspa, llot_vals, color = 'black')
    # plt.plot(linspa, llot_lower, ls = '--', color = 'red')
    # plt.plot(linspa, llot_upper, ls = '--', color = 'blue')

    # plt.show()



    try:
        alpha_opt = root_scalar(target_central, bracket=bracket, method='brentq').root
    except ValueError:
        return None, None, None

    try:
        alpha_upper = root_scalar(target_upper, bracket=bracket, method='brentq').root
    except ValueError:
        alpha_upper = bracket[0]

    try:
        alpha_lower = root_scalar(target_lower, bracket=bracket, method='brentq').root
    except ValueError:
        alpha_lower = bracket[1]


    return alpha_opt, alpha_lower, alpha_upper
