#!/usr/bin/env python
from src.PACS.global_phoflux import phoflux 
from src.common.config import ProjectPaths_88Sr as PP
from src.common.misc import UArrayWrapper
from src.common.runs import runs 
from src.RSA.voigt_tensor import pymc_voigt_cross_section
from pathlib import Path

from external.ries.ries.constituents.isotope import Isotope
from external.ries.ries.constituents.state import GroundState, State
from external.ries.ries.constituents.element import natural_elements
from external.ries.ries.resonance.voigt import Voigt
from external.ries.ries.resonance.debye_model import effective_temperature_debye_approximation, room_temperature_T_D

import matplotlib.pyplot as plt
from scipy.integrate import nquad
from scipy.interpolate import interp1d
from scipy.constants import physical_constants
import numpy as np
import pickle
from functools import partial
import pymc as pm
import pytensor.tensor as pt
import pytensor
from pytensor.tensor.random.utils import RandomStream


ana_dir = PP.ANA_DIR




# def Doppler_cross_section(E_x, sigma_max):
#     t = np.sqrt() 
#     return sigma_max * np.sqrt(np.pi / t)


# def init_isotope(Z: int, A:int, excited_states_dict: dict)->Isotope:
#     return Isotope(Z, A, natural_elements[Z].isotopes[A].amu, 
#                    excited_states=excited_states_dict)


def calculate_avg_g0(Eg, photoabs, N_levels):
    # Eg in MeV, photoabs in mb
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
    def __init__(self, beamenergy):
        self.beamenergy = beamenergy
        self.runnrs = np.array([i for i in runs.keys() 
                                if ((runs[i]['ebeam'] == beamenergy) 
                                and (runs[i]['beamuse'] == True))])
        self.absorbers = np.array([runs[i]['absorber'] for i in self.runnrs])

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
        with open(f'{ana_dir}/gen/PACS/Results/el_and_inel_cs.pkl', 'rb') as f:
            self.cs_dict = pickle.load(f)
        self.pacs_runs = UArrayWrapper.weighted_mean(
                    UArrayWrapper.merge_list(
                    [np.sum([x for x in self.cs_dict[self.beamenergy][run].values()]) for run in self.runnrs]
                    ))

        self.window_size = self.linspa_flux[-1], self.linspa_flux[0]

        self.model = self.set_model()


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



    def set_model(self):
        with pm.Model() as model:
            nld = pm.TruncatedNormal('NLD', mu = 400, sigma = 50, lower = 300, upper = 500)





            # # create a set of nuclear states in the photon beam energy range. 
            # # Strengths based on the average photoabsorption cross section and varied with Porter-Thomas fluctuations 
            # # Number of levels based on the nuclear level densities. 

            
            self.number_of_levels = nld * (self.window_size[0] - self.window_size[-1]) / 1000


            # Assume uniform distribution within photon beam energy window 
            level_energies = pt.random.uniform(low = self.window_size[-1], 
                                            high = self.window_size[0], 
                                            size = self.number_of_levels)
            
            gamma_0_avg = calculate_avg_g0(level_energies /1000 , 
                                        self.pacs_runs.n, 
                                        self.number_of_levels)
            gamma_0 = pt.random.chisquare(df=1, size=self.number_of_levels) * gamma_0_avg




            # dimensions of all arrays for integrand are (states, e, z)
            E_r_2d = level_energies
            g0_2d = gamma_0
            E_linspa = pt.linspace(E_r_2d - 1e-4, E_r_2d + 1e-4, 100)


            # define integrand of reactions integral as a function of E
            def integrand(E, z_i, z_f):


                sigma_resonance = pymc_voigt_cross_section(
                    E = E / 1e3, # give resonance enrgy and energy array in keV. divide by 1e3 to match eV as function demands
                    E_R = E_r_2d[None, :] / 1e3, 
                    gamma_0 = g0_2d * 1e6, 
                    gamma_tot = g0_2d * 1.1 * 1e6, 
                    amu=natural_elements[38].isotopes[88].amu
                )


                abs_factor =  pt.exp(- sigma_resonance * z_i) - pt.exp(- sigma_resonance * z_f)


                
                product = sigma_resonance * abs_factor * pt.interp(E, self.linspa_flux, self.flux_model_inc)

                return product
            
            R = []
            for abs in [0, 1, 3, 5]:
                # calculate integral for each state using trapezoidal rule 
                reactions_utr_states = pt.sum(integrand(E_linspa, *self.z_integral_bounds(abs, 'UTR')), axis = 0) * (E_linspa[1, :] - E_linspa[0, :])
                reactions_gv_states = pt.sum(integrand(E_linspa, *self.z_integral_bounds(abs, 'GV')), axis = 0) * (E_linspa[1, :] - E_linspa[0, :])

                # sum over all states 
                reactions_utr = pt.sum(reactions_utr_states) / sca_I_areal_density
                reactions_gv = pt.sum(reactions_gv_states) / sca_II_areal_density



                R.append(1 - reactions_gv / reactions_utr)

            R = pm.Deterministic('R', pt.stack(R))
            
            r_experiment = pm.Normal('r_obs', R, observed = [0.10644913151039237, 0.23051980812691375, 0.4270514982078889, 0.5638677923685597])

            return model


        
    
    def sample_model(self, ndraws=1000, tune=1000, burn=1000, thin=5):
        '''
        Compile the model by simply executing this function. You could adjust the parameters 
        of the pm.sample function if you have problems with convergence, but this shouldn't be necessary usually.
        '''

        with self.model:
            self.trace = pm.sample(ndraws, tune=tune, chains=2, nuts_sampler='numpyro')    

        save_dir = (Path(ana_dir).resolve() / "gen" / "SA" /"Results")
        save_dir.mkdir(parents=True, exist_ok=True)
        self.trace.to_netcdf(f"{save_dir}/rsa_model_bayes_test0.nc")
        print("Done! Results were saved to .nc file")



        



a = model_R_withNLD(8.54)
a.sample_model()




    