#!/usr/bin/env python

from src.RSA.g0g_interp import T_from_nld_ct_spin1, interp_b0_3d
from src.PACS.global_phoflux import phoflux 
from src.common.config import ProjectPaths_88Sr as PP
from src.common.misc import UArrayWrapper
from src.common.runs import runs 
from src.RSA.voigt_tensor import np_voigt_cross_section

from external.ries.ries.constituents.isotope import Isotope
from external.ries.ries.constituents.element import natural_elements

from scipy.interpolate import interp1d
from scipy.constants import physical_constants
import numpy as np
import pickle
import matplotlib.pyplot as plt

ana_dir = PP.ANA_DIR




def Doppler_cross_section(E_x, sigma_max):
    t = np.sqrt() 
    return sigma_max * np.sqrt(np.pi / t)


def init_isotope(Z: int, A:int, excited_states_dict: dict)->Isotope:
    return Isotope(Z, A, natural_elements[Z].isotopes[A].amu, 
                   excited_states=excited_states_dict)


def calculate_avg_g0(Eg, photoabs, N_levels):
    # Eg in MeV, photoabs in mb
    # return 8.674e-08 * Eg*Eg * photoabs / N_levels
    return 8.674e-08 * Eg*Eg * photoabs / N_levels


sr84_nat_enrichment = 0.0056
sr86_nat_enrichment = 0.0986
sr87_nat_enrichment = 0.0700
sr88_nat_enrichment = 0.8258

def molar_mass_SrCO3_natural():
    
    molar_mass_Sr = sr84_nat_enrichment*natural_elements[38].isotopes[84].amu + sr86_nat_enrichment*natural_elements[38].isotopes[86].amu + sr87_nat_enrichment*natural_elements[38].isotopes[87].amu + sr88_nat_enrichment*natural_elements[38].isotopes[88].amu
    molar_mass_C = 0.989*natural_elements[6].isotopes[12].amu + 0.011*natural_elements[6].isotopes[13].amu
    molar_mass_O = 0.99757*natural_elements[8].isotopes[16].amu + 0.00038*natural_elements[8].isotopes[17].amu + 0.00205*natural_elements[8].isotopes[18].amu
    molar_mass = molar_mass_Sr + molar_mass_C + 3*molar_mass_O

    return molar_mass

def molar_mass_SrCO3_enriched(): 
    # according to data sheet from ISOFLEX USA from Sept. 14, 2022
    
    molar_mass_Sr = 0.00019*natural_elements[38].isotopes[86].amu + 0.00066*natural_elements[38].isotopes[87].amu + 0.99915*natural_elements[38].isotopes[88].amu
    molar_mass_C = 0.989*natural_elements[6].isotopes[12].amu + 0.011*natural_elements[6].isotopes[13].amu
    molar_mass_O = 0.99757*natural_elements[8].isotopes[16].amu + 0.00038*natural_elements[8].isotopes[17].amu + 0.00205*natural_elements[8].isotopes[18].amu
    molar_mass = molar_mass_Sr + molar_mass_C + 3*molar_mass_O

    return molar_mass


mass_sca1 = 2.471 # g 
radius_sca1 = 1.00 # cm
mass_sca2 = 4.250 # g 
radius_sca2 = 1.25 # cm
mass_abs_1box = 41.6678 # Box10
mass_abs_3box = 41.4107 + 40.0976 + 41.9718 # Box8 + Box5 + Box9
mass_abs_5box = 40.6731 + 41.2544 + 40.7531 + 40.8209 + 41.2577 # Box7 + Box1 + Box2 + Box4 + Box3
radius_abs = 1.50 # cm


def calc_areal_density(radius, mass, molar_mass, enrichment):
    return enrichment * (mass*1e-3 / (molar_mass*physical_constants['atomic mass constant'][0])) / (np.pi*((radius*1e-02)*1e15)**2) 



sca_I_areal_density = calc_areal_density(radius_sca1, mass_sca1, molar_mass_SrCO3_enriched(), 0.99915)
sca_II_areal_density = calc_areal_density(radius_sca2, mass_sca2, molar_mass_SrCO3_enriched(), 0.99915)
abs_areal_density_1box = calc_areal_density(radius_abs, mass_abs_1box, molar_mass_SrCO3_natural(), 0.8258)
abs_areal_density_3box = calc_areal_density(radius_abs, mass_abs_3box, molar_mass_SrCO3_natural(), 0.8258)
abs_areal_density_5box = calc_areal_density(radius_abs, mass_abs_5box, molar_mass_SrCO3_natural(), 0.8258)




# the idea behind the code is to calculate the correlation between the integral self absorption R_bar 
# and the nuclear level density based on different nuclear level densities. 
# For that, an nucleus with a certain level density is assumed and the absorption 
# is calculated (based on the average photoabsorption cross section, that was determined in the UTR NRF experiment)
# the output should give a function R_bar(NLD)
class model_R_withNLD:
    def __init__(self, beamenergy, cs : float = None):
        self.beamenergy = beamenergy
        self.runnrs = np.array([i for i in runs.keys() 
                                if ((runs[i]['ebeam'] == beamenergy) 
                                and (runs[i]['beamuse'] == True)
                                and i not in [85, 132])])
        self.absorbers = np.array([runs[i]['absorber'] for i in self.runnrs])
        self.cs = cs

        # define the photon flux spectrum 
        self.flux_inst = phoflux(self.runnrs[0])
        self.linspa_flux = self.flux_inst.linspa[self.flux_inst.mask_tenpercent]
        self.flux_model_inc = self.flux_inst.models[0][self.flux_inst.mask_tenpercent]

        self.flux_interp = interp1d(
            self.linspa_flux, 
            self.flux_model_inc, 
            kind='linear', 
            bounds_error=False, 
            fill_value=0.0
        )   


        # get photoabsorption cross section from NRF experiment in UTR
        with open(f'{ana_dir}/gen/PACS/Results/el_and_inel_cs_new.pkl', 'rb') as f:
            self.cs_dict = pickle.load(f)
        # get experimentally determined self absorption
        with open(f'{ana_dir}/gen/SA/Results/RSA_exp_results_{beamenergy}MeV.pkl', 'rb') as f:
            self.exp_results = pickle.load(f)
            self.absorbers_list = self.exp_results[0]
            self.r_bar_e1_exp = self.exp_results[1]
            self.r_bar_m1_exp = self.exp_results[2]

        self.pacs_runs = UArrayWrapper.weighted_mean(
            UArrayWrapper.merge_list(
            [np.sum([x for key, x in self.cs_dict[self.beamenergy][run].items() if key== 'cs_e1']) for run in self.runnrs]
            ))
            
        self.b0 = UArrayWrapper.weighted_mean(
            UArrayWrapper.merge_list(
            [np.sum([x for key, x in self.cs_dict[self.beamenergy][run].items() if key== 'b0']) for run in self.runnrs]
            ))


        self.window_size = self.linspa_flux[-1], self.linspa_flux[0]


    def z_integral_bounds(self, nr_absorber: int, room: str):

        if nr_absorber == 5:
            d_absorber = abs_areal_density_5box
        elif nr_absorber == 3:
            d_absorber = abs_areal_density_3box
        elif nr_absorber == 1:
            d_absorber = abs_areal_density_1box
        else:
            d_absorber = 0


        z_lower_utr = 0 
        z_lower_gv = d_absorber + sca_I_areal_density
        z_upper_utr = sca_I_areal_density 
        z_upper_gv = d_absorber + sca_I_areal_density + sca_II_areal_density

        if room == 'UTR': 
            return z_lower_utr, z_upper_utr
        elif room == 'GV':
            return z_lower_gv, z_upper_gv


    def compute_R_model(self, nld, abs_box):
        # np.random.seed(43)
        N_MAX = 2000
        u_energies = np.random.uniform(0, 1, size=N_MAX)
        # u_widths   = np.random.chisquare(df=1, size=N_MAX)
        u_widths   = np.random.chisquare(df=2, size=N_MAX)


        E_window = self.window_size[0] - self.window_size[-1]
        
        n_levels = int(nld * E_window / 1000.0)
        level_energies = self.window_size[-1] + u_energies[:n_levels] * E_window

        # if self.cs == None: 
        #     gamma_0_avg = calculate_avg_g0(level_energies / 1000.0, self.pacs_runs.n, n_levels)
        # else:
        #     gamma_0_avg = calculate_avg_g0(level_energies / 1000.0, self.cs, n_levels)

        if self.cs == None: 
            gamma_0_avg = calculate_avg_g0(level_energies / 1000.0, self.pacs_runs.n, nld)
        else:
            gamma_0_avg = calculate_avg_g0(level_energies / 1000.0, self.cs, nld)

        gamma_0 = u_widths[:n_levels] * gamma_0_avg
        E_linspace =  np.linspace(level_energies - 1e-1, level_energies + 1e-1, 1000)

        # introduce interpolation based on dicebox data for b0(g0) to get the total width 
        T_ct = T_from_nld_ct_spin1(nld, self.beamenergy, 1.48) # get LD parameter in the CT model for given NLD and beam energy 
        b0_interp = interp_b0_3d((self.beamenergy * 1000, T_ct, gamma_0 * 1e6)   )
        gamma = (b0_interp ** -1) * gamma_0



        def integrand(E, z_i, z_f): 
            sigma_r = np_voigt_cross_section(
                    E = E / 1e3, 
                    E_R = level_energies / 1e3,
                    gamma_0 = gamma_0 * 1e6,
                    gamma_tot = gamma * 1e6,
                    amu = natural_elements[38].isotopes[88].amu
            )
            
            abs_factor =  np.exp(- sigma_r * z_i) - np.exp(- sigma_r * z_f)

            product = sigma_r * abs_factor * self.flux_interp(E)
        
            return product

        reactions_utr_states = np.sum(integrand(E_linspace, 
                                                *self.z_integral_bounds(abs_box, 'UTR'))
                                                ) * (E_linspace[1, :] - E_linspace[0, :] )
        reactions_gv_states = np.sum(integrand(E_linspace, 
                                                *self.z_integral_bounds(abs_box, 'GV'))
                                                ) * (E_linspace[1, :] - E_linspace[0, :] )

        reactions_utr = np.sum(reactions_utr_states) / sca_I_areal_density
        reactions_gv = np.sum(reactions_gv_states) / sca_II_areal_density
        
        return 1.0 - (reactions_gv / reactions_utr)



    def calc_nld_curve(self, grid, absorber, nr_samples):
        nld_grid = np.arange(*grid) 


        r_grid = []
        for nld in nld_grid:
            print(f'Calculate NLD {nld}')
            r = []
            for sample in range(nr_samples):
                # print('Nr_samples:', sample)
                r.append(self.compute_R_model(nld, absorber))

            r_mean = r
            r_grid.append(r_mean)

        return r_grid
            

        # plt.plot(nld_grid, 1 - np.array(r_grid), color = 'black')

with open(f'{ana_dir}/gen/SA/Results/RSA_exp_results_new.pkl', 'rb') as f:
        rsa_dict = pickle.load(f)

cs_list = [0.1, 0.5, 1, 2, 3, 5, 7, 9, 12, 15, 17.5, 20]
# for beam, beamdict in rsa_dict.items():     
for beam in [ 6.35,4.74]:     
# for beam in [11.2, 10.53, 9.63, 8.54, 7.81, 7.15, 6.35,4.74]:     
    for cross_secs in cs_list:
        for grid in [(10, 520, 20), (450, 1450, 50), (1450, 1700, 50)]:   
        # for grid in [(1450, 1700, 50)]:   
            a = model_R_withNLD(beam, cs = cross_secs)
            print(f'Calculate for energy {beam} MeV with {cross_secs} mb')
            nr_sample = 500
            # grid = (1400, 2050, 50)
            # grid = (10, 520, 20)
            # grid = (450, 1450, 50)

            results = []
            for abs in [0, 1, 3, 5]:
                print(f'Calculate for absorber {abs}')
                results.append(a.calc_nld_curve(grid, abs, nr_samples = nr_sample))


            path = f'{ana_dir}/gen/SA/Results/RSA_curves_{nr_sample}_[{grid[0]},{grid[1]},{grid[2]}]_{beam}MeV_{cross_secs}mb_g0g_2nu.pkl'
            print(f'Saving results in {path}')
            with open(path, 'wb') as f:
                pickle.dump(results, f)
