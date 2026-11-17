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

    nr_sample, nr_sample_high, nr_sample_high2 = 500, 500, 500
    grid = (10, 520, 20)
    grid_high = (450, 1450, 50)
    grid_high2 = (1450, 1700, 50)

    nld_grid = np.append(np.arange(*grid), np.arange(*grid_high))
    cs_grid = [0.1, 0.5, 1, 2, 3, 5, 7, 9, 12, 15, 17.5, 20]
    e_grid = [11.2, 10.53, 9.63, 8.54, 7.81, 7.15, 6.35]# runlist

    R_e, R_e_std = [], []
    for beam in e_grid:
        R_cs, R_cs_std = [], []
        for cs_val in cs_grid:
            path = f'{ana_dir}/gen/SA/Results/RSA_curves_{nr_sample}_[{grid[0]},{grid[1]},{grid[2]}]_{beam}MeV_{cs_val}mb_g0g.pkl'
            with open(path, 'rb') as f:
                sim_res = pickle.load(f)

            path_high =  f'{ana_dir}/gen/SA/Results/RSA_curves_{nr_sample_high}_[{grid_high[0]},{grid_high[1]},{grid_high[2]}]_{beam}MeV_{cs_val}mb_g0g.pkl'
            with open(path_high, 'rb') as f:
                sim_res_high = pickle.load(f)


            path_high2 =  f'{ana_dir}/gen/SA/Results/RSA_curves_{nr_sample_high2}_[{grid_high2[0]},{grid_high2[1]},{grid_high2[2]}]_{beam}MeV_{cs_val}mb_g0g.pkl'
            with open(path_high2, 'rb') as f:
                sim_res_high2 = pickle.load(f)

            R_abs = np.array(np.mean(sim_res[[0, 1, 3, 5 ].index(abs)], axis = 1))
            R_abs_std = np.array(np.std(sim_res[[0, 1, 3, 5 ].index(abs)], axis = 1))

            R_abs_high = np.array(np.mean(sim_res_high[[0, 1, 3, 5 ].index(abs)], axis = 1))
            R_abs_high_std = np.array(np.std(sim_res_high[[0, 1, 3, 5 ].index(abs)], axis = 1))


            R_abs_high2 = np.array(np.mean(sim_res_high2[[0, 1, 3, 5 ].index(abs)], axis = 1))
            R_abs_high_std2 = np.array(np.std(sim_res_high2[[0, 1, 3, 5 ].index(abs)], axis = 1))


            x_low = np.arange(*grid)
            x_high = np.arange(*grid_high)
            x_high2 = np.arange(*grid_high2)

            y_low = R_abs
            y_high = R_abs_high
            y_high2 = R_abs_high2

            y_low_std = R_abs_std 
            y_high_std = R_abs_high_std
            y_high_std2 = R_abs_high_std2

            split_val = 450
            mask_low = x_low < split_val      
            mask_high = (x_high >= split_val)



            nld_merge = np.concatenate([x_low[mask_low], x_high[mask_high], x_high2])
            y_merge = np.concatenate([y_low[mask_low], y_high[mask_high], y_high2])
            y_merge_std = np.concatenate([y_low_std[mask_low], y_high_std[mask_high], y_high_std2])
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




nld_grid = np.arange(30, 1700, 10)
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
    
from scipy.stats import gaussian_kde

def get_nld_from_r_mc(r: UArrayWrapper, abs: int, e_beam: float, cs: UArrayWrapper, num_samples: int = 10000):
    idx_abs = [0, 1, 3, 5].index(abs)
    
    r_samples = np.random.normal(r.n, r.s, num_samples)
    cs_samples = np.random.normal(cs.n, cs.s, num_samples)
    
    nld_results = []
    
    for r_val, cs_val in zip(r_samples, cs_samples):
        def sim_abs_sample(nld):
            return np.random.normal(r_tensor[idx_abs]([e_beam, cs_val, nld]),
                                    r_tensor_err[idx_abs]([e_beam, cs_val, nld]),
                                    1)
        
        try:
            res = root_scalar(lambda x: sim_abs_sample(x) - r_val, bracket=[nld_grid[0], nld_grid[-1]])
            if res.converged:
                nld_results.append(res.root)
        except:
            continue
            
    nld_results = np.array(nld_results)
    
    if len(nld_results) == 0:
        return None, None, None
        
    nld_opt = np.percentile(nld_results, 50)       # Median
    nld_lower = nld_opt - np.percentile(nld_results, 16) # 16. Perzentil (Untere Grenze)
    nld_upper = np.percentile(nld_results, 84) - nld_opt # 84. Perzentil (Obere Grenze)
    
    nld_dist_inter = gaussian_kde(nld_results)

    return nld_dist_inter, nld_opt, nld_lower, nld_upper


def get_nld_from_r_gvgv_mc(r, abs: int, e_beam: float, cs, num_samples: int = 10000):
    idx_abs = [0, 1, 3, 5].index(abs)
    idx_0 = 0 if e_beam != 7.15 else 1

    r_mean = r.n if hasattr(r, 'n') else r
    r_std = r.s if hasattr(r, 's') else 0.01  

    cs_mean = cs.n if hasattr(cs, 'n') else cs
    cs_std = cs.s if hasattr(cs, 's') else 0.0

    r_samples = np.random.normal(r_mean, r_std, num_samples)
    if cs_std > 0:
        cs_samples = np.random.normal(cs_mean, cs_std, num_samples)
    else:
        cs_samples = np.full(num_samples, cs_mean)

    nld_results = []

    for r_val, cs_val in zip(r_samples, cs_samples):
        def sim_abs_sample(nld):
            val_abs = r_tensor[idx_abs]([e_beam, cs_val, nld])
            val_0 = r_tensor[idx_0]([e_beam, cs_val, nld])
            return 1.0 - ((1.0 - val_abs) / (1.0 - val_0))

        try:
            res = root_scalar(lambda x: sim_abs_sample(x) - r_val, bracket=[nld_grid[0], nld_grid[-1]])
            if res.converged:
                nld_results.append(res.root)
        except:
            continue  

    nld_results = np.array(nld_results)

    if len(nld_results) == 0:
        return None, None, None, None

    nld_opt = np.percentile(nld_results, 50)          # Median / bester Wert
    nld_lower = nld_opt - np.percentile(nld_results, 16) # Unterer 1-sigma Fehler
    nld_upper = np.percentile(nld_results, 84) - nld_opt # Oberer 1-sigma Fehler

    nld_dist_inter = gaussian_kde(nld_results)

    return nld_dist_inter, nld_opt, nld_lower, nld_upper


mod_dir = f'{ana_dir}/input/model_calcs/simple_tables'

def get_model(model_nr: int, base_dir: str = 'ld_1.0', parity : str ='m', en: str = 'S_n', spin: bool = False ):
    ld_dir = f'{mod_dir}/{base_dir}/ldmodel{model_nr}'

    par_str = 'minus' if parity == 'm' else 'plus'

    e_ld, ld = np.loadtxt(f'{ld_dir}/Sr88_nld_1{par_str}.dat', unpack=True) 

    if spin: 
        spin, ldm, ldp = np.loadtxt(f'{ld_dir}/Sr88_spin_{en}MeV.dat', unpack = True)
    else: 
        e_ld, ld = np.loadtxt(f'{ld_dir}/Sr88_nld_1{par_str}.dat', unpack=True) 

        return e_ld, ld 