from scipy.interpolate import RegularGridInterpolator
from scipy.optimize import curve_fit, root_scalar
from src.common.config import ProjectPaths_88Sr as PP 
import numpy as np

ana_dir = PP.ANA_DIR
dice_dir = f'{ana_dir}/external/Dicebox/88Sr/dicebox'

# def fit_func(x, a, b, c):
#     return a + (b * x) / (c + x)


def fit_func(x, a):
    # return 1 - a * np.exp(b * x)
    return x / (x+ a)




E_arr = np.array([6000, 8000, 9000, 10000])         
T_arr = np.array([0.75, 0.85, 0.91, 0.96, 1.10])    
suffix_T = ['_10Klvl', '_1000lvl', '_500lvl', '', '_100lvl']    
G0_arr = np.linspace(0, 10, 500)                   


b0_3d_data = np.zeros((len(E_arr), len(T_arr), len(G0_arr)))

for i, energy in enumerate(E_arr):
    for j, T in enumerate(T_arr):
        file = f'{dice_dir}/{str(energy)}{suffix_T[j]}/strength_vs_b0_avg.dat'
        g0, b0, d_b0 = np.loadtxt(file, unpack = True, usecols=[0, 1, 2])


        m = np.where((b0 != 0) & (d_b0 != 1))

        # par, dpar = curve_fit(fit_func, g0[m], b0[m], p0 = [0.57622105, 0.43447476, 0.21799926])
        par, dpar = curve_fit(fit_func, g0[m], b0[m])


        
        b0_interp_1d = fit_func(G0_arr, *par)
        b0_3d_data[i, j, :] = b0_interp_1d

interp_b0_3d = RegularGridInterpolator(
    (E_arr, T_arr, G0_arr), 
    b0_3d_data, 
    bounds_error=False, 
    fill_value=None, 
    method = 'linear'
)


def spin_cutoff(E, E0=1.48, A=88):
    U = np.maximum(E - E0, 1e-3)
    sigma_sq = 0.0146 * (A**(5/3)) * np.sqrt(U)
    return sigma_sq

def nld_ct_spin1(T, E, E0=1, A=88):
    rho_tot = (1 / T) * np.exp((E - E0) / T)
    sigma_sq = spin_cutoff(E, E0, A=A)
    f_J1 = (3.0 / (2.0 * sigma_sq)) * np.exp(-4.5 / (2.0 * sigma_sq))
    return rho_tot * f_J1 / 2

def T_from_nld_ct_spin1(nld_target, E, E0, A=88, T_bounds=(0.1, 5.0)):
    objective = lambda T: nld_ct_spin1(T, E, E0, A=A) - nld_target
    res = root_scalar(objective, bracket=T_bounds, method='brentq')
    
    if res.converged:
        return res.root
    else:
        raise RuntimeError(f"No T for this NLD")
    