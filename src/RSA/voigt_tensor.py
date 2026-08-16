import pytensor.tensor as pt
import numpy as np



def pymc_voigt_cross_section(E, E_R, gamma_0, gamma_tot, amu, T_eff=340.0):

    k_B = 8.617333e-5      # eV / K
    hbar_c = 197.32698     
    amu_eV = amu * 931.494e6 # eV
    
    g = 3.0
    lambda_bar_sq = (hbar_c / (E_R))**2  # fm^2 # give E_R in MeV
    sigma_max = 2.0 * pt.pi * g * lambda_bar_sq * (gamma_0 / gamma_tot)  # in fm^2
    
    gamma_L = gamma_tot

    sigma_D = E_R * 1e6 * pt.sqrt((k_B * T_eff) / amu_eV)
    gamma_G = 2.35482 * sigma_D  
    
    # voigt approx
    gamma_V = 0.5346 * gamma_L + pt.sqrt(0.2166 * (gamma_L**2) + (gamma_G**2))
    # with mixing eta
    eta = 1.36603 * (gamma_L / gamma_V) - 0.47719 * (gamma_L / gamma_V)**2 + 0.11116 * (gamma_L / gamma_V)**3
    
    dE = (E - E_R) * 1e6 # get eV
    
    # Lorentz
    profile_L = (1.0 / (pt.pi * (gamma_V / 2.0))) / (1.0 + (2.0 * dE / gamma_V)**2)
    # Gauß 
    profile_G = (2.0 / gamma_V) * pt.sqrt(pt.log(2.0) / pt.pi) * pt.exp(-4.0 * pt.log(2.0) * (dE / gamma_V)**2)
    
    # Normalised Voigt-Form
    voigt_profile = eta * profile_L + (1.0 - eta) * profile_G
    
    # scaling to integrated area 
    area = (pt.pi / 2.0) * sigma_max * gamma_tot
    
    sigma = area * voigt_profile
    return sigma

def np_voigt_cross_section(E, E_R, gamma_0, gamma_tot, amu, T_eff=340.0):

    k_B = 8.617333e-5      # eV / K
    hbar_c = 197.32698     
    amu_eV = amu * 931.494e6 # eV
    
    g = 3.0
    lambda_bar_sq = (hbar_c / (E_R))**2  # fm^2 # give E_R in MeV
    sigma_max = 2.0 * np.pi * g * lambda_bar_sq * (gamma_0 / gamma_tot)  # in fm^2
    
    gamma_L = gamma_tot

    sigma_D = E_R * 1e6 * np.sqrt((k_B * T_eff) / amu_eV)
    gamma_G = 2.35482 * sigma_D  
    
    # voigt approx
    gamma_V = 0.5346 * gamma_L + np.sqrt(0.2166 * (gamma_L**2) + (gamma_G**2))
    # with mixing eta
    eta = 1.36603 * (gamma_L / gamma_V) - 0.47719 * (gamma_L / gamma_V)**2 + 0.11116 * (gamma_L / gamma_V)**3
    
    dE = (E - E_R) * 1e6 # get eV
    
    # Lorentz
    profile_L = (1.0 / (np.pi * (gamma_V / 2.0))) / (1.0 + (2.0 * dE / gamma_V)**2)
    # Gauß 
    profile_G = (2.0 / gamma_V) * np.sqrt(np.log(2.0) / np.pi) * np.exp(-4.0 * np.log(2.0) * (dE / gamma_V)**2)
    
    # Normalised Voigt
    voigt_profile = eta * profile_L + (1.0 - eta) * profile_G
    
    # scaling to integrated area 
    area = (np.pi / 2.0) * sigma_max * gamma_tot
    
    sigma = area * voigt_profile
    return sigma

