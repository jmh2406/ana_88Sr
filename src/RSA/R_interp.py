from src.common.misc import UArrayWrapper
from src.common.config import ProjectPaths_88Sr as PP 
import pickle 
import numpy as np
from src.common.runs import runs 
import matplotlib.pyplot as plt
from scipy.interpolate import interp1d, RegularGridInterpolator
from scipy.optimize import root_scalar

ana_dir = PP.ANA_DIR

runlist = np.unique([rundict['ebeam'] for run, rundict in runs.items() if (rundict['ebeam']!= None) and (rundict['ebeam'] not in [11.2, 5.85, 6.95])])




def get_nld_from_r_interp(abs: int)-> tuple: 

    nr_sample, nr_sample_high = 100, 100
    grid = (10, 520, 20)
    grid_high = (450, 1450, 50)
    nld_grid = np.append(np.arange(*grid), np.arange(*grid_high))
    cs_grid = [0.1, 0.5, 1, 2, 3, 5, 7, 9, 12, 15, 17.5, 20]
    e_grid = runlist

    R_e, R_e_std = [], []
    for beam in e_grid:
        R_cs, R_cs_std = [], []
        for cs_val in cs_grid:
            path = f'{ana_dir}/gen/SA/Results/RSA_curves_{nr_sample}_[{grid[0]},{grid[1]},{grid[2]}]_{beam}MeV_{cs_val}mb.pkl'
            with open(path, 'rb') as f:
                sim_res = pickle.load(f)

            path_high =  f'{ana_dir}/gen/SA/Results/RSA_curves_{nr_sample_high}_[{grid_high[0]},{grid_high[1]},{grid_high[2]}]_{beam}MeV_{cs_val}mb.pkl'
            with open(path_high, 'rb') as f:
                sim_res_high = pickle.load(f)

            R_abs = np.array(np.mean(sim_res[[0, 1, 3, 5 ].index(abs)], axis = 1))
            R_abs_std = np.array(np.std(sim_res[[0, 1, 3, 5 ].index(abs)], axis = 1))

            R_abs_high = np.array(np.mean(sim_res_high[[0, 1, 3, 5 ].index(abs)], axis = 1))
            R_abs_high_std = np.array(np.std(sim_res_high[[0, 1, 3, 5 ].index(abs)], axis = 1))


            x_low = np.arange(*grid)
            x_high = np.arange(*grid_high)

            y_low = R_abs
            y_high = R_abs_high
            y_low_std = R_abs_std 
            y_high_std = R_abs_high_std

            split_val = 450
            mask_low = x_low < split_val      
            mask_high = (x_high >= split_val)


            nld_merge = np.concatenate([x_low[mask_low], x_high[mask_high]])
            y_merge = np.concatenate([y_low[mask_low], y_high[mask_high]])
            y_merge_std = np.concatenate([y_low_std[mask_low], y_high_std[mask_high]])
            # sim_abs = PchipInterpolator(x_merge, y_merge)
            # sim_abs_std = PchipInterpolator(x_merge, y_merge_std)

            # R_abs = np.append(R_abs, R_abs_high)
            # R_abs_std = np.append(R_abs_std, R_abs_high_std)


            R_cs.append(y_merge)
            R_cs_std.append(y_merge_std)
        R_cs = np.array(R_cs)
        R_cs_std = np.array(R_cs_std)
        R_e.append(R_cs)
        R_e_std.append(R_cs_std)


    R_e = np.array(R_e)
    R_e_std = np.array(R_e_std)



    R_inter = RegularGridInterpolator(
        (e_grid, cs_grid, nld_merge), R_e, method='linear', bounds_error=False, fill_value=None
    )
    R_inter_std = RegularGridInterpolator(
        (e_grid, cs_grid, nld_merge), R_e_std, method='linear', bounds_error=False, fill_value=None
    )


    return R_inter, R_inter_std




nld_grid = np.arange(10, 1450, 10)
cs_grid = np.arange(0.1, 20, 0.1)
e_grid = np.arange(6, 12, 0.3)



r_tensor, r_tensor_err = [], [] # dims (absorber, beamenergy, cross section, nld)
for absorber in [0, 1, 3, 5]:
    r_interp, r_interp_std = get_nld_from_r_interp(absorber)
    r_tensor.append(r_interp)
    r_tensor_err.append(r_interp_std)



def get_nld_from_r(r: UArrayWrapper, abs: int, e_beam:float, cs: UArrayWrapper, get_simabs: bool = False):

    idx_abs = [0, 1, 3, 5].index(abs)

    def sim_abs(nld):
        return r_tensor[idx_abs]([e_beam, cs.n, nld])

    def sim_abs_std(nld):    
        if cs.s == 0:
            return r_tensor_err[idx_abs]([e_beam, cs.n, nld])
        
        else: 
            err_sim = r_tensor_err[idx_abs]([e_beam, cs.n, nld])

            eps = 1e-3 * cs.n if cs.n != 0 else 1e-4 
            r_plus = r_tensor[idx_abs]([e_beam, cs.n + eps, nld])
            r_minus = r_tensor[idx_abs]([e_beam, cs.n - eps, nld])
            dR_dcs = (r_plus - r_minus) / (2* eps)

            err_cs = dR_dcs * cs.s # gaussche fehlerfortpflanung via derivative 


            return np.sqrt(err_sim ** 2 + err_cs ** 2)



    if get_simabs:
        return sim_abs, sim_abs_std

    try:    
        nld_opt = root_scalar(lambda x: sim_abs(x) - r.n, bracket=[nld_grid[0],  nld_grid[-1]])['root']
        try: 
            nld_lower = root_scalar(lambda x: (sim_abs(x) - sim_abs_std(x)) - (r.n + r.s), bracket=[nld_grid[0], nld_grid[-1]])['root']
            try: 
                nld_upper = root_scalar(lambda x: (sim_abs(x) + sim_abs_std(x)) - (r.n - r.s), bracket=[nld_grid[0], nld_grid[-1]])['root']
            except: 
                nld_upper = nld_grid[-1]
        except:
                nld_lower = 0
                try: 
                    nld_upper = root_scalar(lambda x: (sim_abs(x) + sim_abs_std(x)) - (r.n - r.s), bracket=[nld_grid[0], nld_grid[-1]])['root']
                
                except: 
                     nld_upper = nld_grid[-1]
        
        return nld_opt,  nld_lower, nld_upper

    except:
        return None, None, None
    


def get_nld_from_r_gvgv(r: UArrayWrapper, abs: int, e_beam:float, cs: float, get_simabs: bool = False):

    idx_abs = [0, 1, 3, 5].index(abs)

    idx_0 = 0 if e_beam != 7.15 else 1

    def sim_abs(nld):
        return 1 - ((1 - r_tensor[idx_abs]([e_beam, cs, nld])) / (1 - r_tensor[idx_0]([e_beam, cs, nld])))

    def sim_abs_std(nld):
        return 1 - ((1 - r_tensor_err[idx_abs]([e_beam, cs, nld])) / (1 - r_tensor_err[idx_0]([e_beam, cs, nld])))

    if get_simabs:
        return sim_abs, sim_abs_std


    try:    
        nld_opt = root_scalar(lambda x: sim_abs(x) - r.n, bracket=[nld_grid[0],  nld_grid[-1]])['root']
        try: 
            nld_lower = root_scalar(lambda x: (sim_abs(x) + sim_abs_std(x)) - (r.n + r.s), bracket=[nld_grid[0], nld_grid[-1]])['root']
            try: 
                nld_upper = root_scalar(lambda x: (sim_abs(x) - sim_abs_std(x)) - (r.n - r.s), bracket=[nld_grid[0], nld_grid[-1]])['root']
            except: 
                nld_upper = nld_grid[-1]
        except:
                nld_lower = 0
                try: 
                    nld_upper = root_scalar(lambda x: (sim_abs(x) - sim_abs_std(x)) - (r.n - r.s), bracket=[nld_grid[0], nld_grid[-1]])['root']
                
                except: 
                     nld_upper = nld_grid[-1]
        
        return nld_opt,  nld_lower, nld_upper

    except:
        return None, None, None