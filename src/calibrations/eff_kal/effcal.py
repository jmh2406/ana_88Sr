import numpy as np 
import matplotlib.pyplot as plt 
import sys
from src.common.config import ProjectPaths_88Sr as PP
from src.common.misc import UArrayWrapper, get_error_band
from src.common.geant_dets import geant_dets
import uproot
from scipy.interpolate import BSpline, splrep
from src.common.xfl_parser import Fit
from src.common.runs import runs as runsja
from src.common.lit_sources import lit as lit_dict
from src.common.lit_sources import activities
from src.common.misc import match_arrays, time_to_secs, UArrayWrapper
from uncertainties.umath import exp
from src.common.setup import get_type_by_name


ana_dir = PP.ANA_DIR
path_fit = f'{PP.ANA_DIR}/fits/eff_fits/'



sim_dir = f"{ana_dir}/gen/deconv/det_response/1p_0p/sim_test10M"
sim_dir_GV = f"{ana_dir}/gen/deconv/det_response/1p_0p/sim_10M_GV"

def make_spline(x_data, y_data)-> np.ndarray:
    spline= splrep(x_data, y_data, k = 4, s = 0.00000001)
    return BSpline(*spline)(x_data)




class efficiency: 
    def __init__(self, cascade = '1.5m_0.5m', 
                       simname = '10M', 
                       simname_GV = '10M_GV',
                       simname_low = '100M_low', 
                       simname_GV_low = '100M_GV_low' ):
        
        self.cascade = cascade
        self.simname = simname
        self.simname_GV = simname_GV
        self.simname_low = simname_low
        self.simname_GV_low = simname_GV_low

        self.sim_dir = f"{ana_dir}/gen/deconv/det_response/{self.cascade}/sim_{self.simname}"
        self.sim_dir_GV = f"{ana_dir}/gen/deconv/det_response/{self.cascade}/sim_{self.simname_GV}"
        self.sim_dir_low = f"{ana_dir}/gen/deconv/det_response/{self.cascade}/sim_{self.simname_low}"
        self.sim_dir_GV_low = f"{ana_dir}/gen/deconv/det_response/{self.cascade}/sim_{self.simname_GV_low}"

        self.energies, self.statistics = np.loadtxt(f'{self.sim_dir}/{self.cascade}_root_hist/sim_{self.cascade}_{self.simname}_hists.dat', usecols=(1,2), unpack=True)
        self.statistics = self.statistics[0].astype(int)
        
        
        self.fep_cnts, self.sep_cnts, self.dep_cnts = {}, {}, {}

        rootdir = f'{self.sim_dir}/{self.cascade}_root_hist'
        rootdir_GV = f'{self.sim_dir_GV}/{self.cascade}_root_hist'
        rootdir_low = f'{self.sim_dir_low}/{self.cascade}_root_hist'
        rootdir_GV_low = f'{self.sim_dir_GV_low}/{self.cascade}_root_hist'


        # ens = np.arange(200, 2000, 100) 

        # self.energies = []
        # for en in ens:
        #     self.energies.append(en)
        #     with uproot.open(f'{rootdir_low}/sim_{self.cascade}_{self.simname_low}_{en}keV_hists.root') as f:
        #         idx = 0
        #         for key_tree, tree in f.items():
        #             if idx < 24:
        #                 det = geant_dets[idx]
        #                 spec = tree.values()

        #                 if en == ens[0]:
        #                     self.fep_cnts[det] = [spec[en]]
        #                     self.sep_cnts[det] = [spec[en - 511]]
        #                     self.dep_cnts[det] = [spec[en - 1022]]

                            
        #                 else: 
        #                     self.fep_cnts[det].append(spec[en])
        #                     self.sep_cnts[det].append(spec[en - 511])
        #                     self.dep_cnts[det].append(spec[en - 1022])

        #             idx += 1

        #     with uproot.open(f'{rootdir_GV_low}/sim_{self.cascade}_{self.simname_GV_low}_{en}keV_hists.root') as f:
        #         idx = 0
        #         for key_tree, tree in f.items():
        #             if idx >= 24:
        #                 det = geant_dets[idx]
        #                 spec = tree.values()

        #                 if en == ens[0]:
        #                     self.fep_cnts[det] = [spec[en]]
        #                     self.sep_cnts[det] = [spec[en - 511]]
        #                     self.dep_cnts[det] = [spec[en - 1022]]

                            
        #                 else: 
        #                     self.fep_cnts[det].append(spec[en])
        #                     self.sep_cnts[det].append(spec[en - 511])
        #                     self.dep_cnts[det].append(spec[en - 1022])

        #             idx += 1


        ens = np.arange(2000, 12000, 200) 

        self.energies = []

        for en in ens:
            if en not in [2800, 3400, 5600, 6800]:
                self.energies.append(en)
                with uproot.open(f'{rootdir}/sim_{self.cascade}_{simname}_{en}keV_hists.root') as f:
                    idx = 0
                    for key_tree, tree in f.items():
                        if idx < 24:
                            det = geant_dets[idx]
                            spec = tree.values()


                            if en == ens[0]:
                                self.fep_cnts[det] = [spec[en]]
                                self.sep_cnts[det] = [spec[en - 511]]
                                self.dep_cnts[det] = [spec[en - 1022]]

                                
                            else: 
                                self.fep_cnts[det].append(spec[en])
                                self.sep_cnts[det].append(spec[en - 511])
                                self.dep_cnts[det].append(spec[en - 1022])

                        idx += 1

                with uproot.open(f'{rootdir_GV}/sim_{self.cascade}_{self.simname_GV}_{en}keV_hists.root') as f:
                    idx = 0
                    for key_tree, tree in f.items():
                        if idx >= 24:
                            det = geant_dets[idx]
                            spec = tree.values()

                            if en == ens[0]:
                                self.fep_cnts[det] = [spec[en]]
                                self.sep_cnts[det] = [spec[en - 511]]
                                self.dep_cnts[det] = [spec[en - 1022]]

                                
                            else: 
                                self.fep_cnts[det].append(spec[en])
                                self.sep_cnts[det].append(spec[en - 511])
                                self.dep_cnts[det].append(spec[en - 1022])
                        idx += 1




    def get_sim_spec(self, det: str, energy: int)-> np.ndarray:
        simdir = self.sim_dir_GV if det[0] == 'G' else self.sim_dir
        simname = self.simname_GV if det[0] == 'G' else self.simname

        return np.loadtxt(f'{simdir}/{self.cascade}_txt/sim_{self.cascade}_{simname}_{energy}keV_{det}.txt') / self.statistics
    

    def save_eff_interp(self, detector: str) -> None:

        if detector == '1' or detector == '3' or detector == 'B2' or detector == 'B4':
            ens_interp = np.arange(0, 12000, 1)
            interp = np.sum([make_spline(ens_interp, np.interp(ens_interp, self.energies, self.fep_cnts[detector + f'_E{j}'] / self.statistics)) for j in range(1, 5)], axis = 0)
            print(interp)
        else:
            ens_interp = np.arange(0, 12000, 1)
            interp = make_spline(ens_interp, np.interp(ens_interp, self.energies, self.fep_cnts[detector] / self.statistics))


        np.savetxt(f'{ana_dir}/gen/calibrations/eff_cal_files/effcal_{detector}.txt', interp)        


        return ens_interp, interp   

        
    def get_peak_data(self, run: int, detector: str) -> np.ndarray:
        typus = 'Clover' if detector in ['1', '3', 'B2', 'B4'] else get_type_by_name(detector)
        file_path = f'{path_fit}/run{run:04d}/run_{run:04d}_{typus}_{detector}.xfl'
        fits = Fit(file_path)
        return fits.energy, fits.vol


    def get_lit_energies(self, run_number: int, detector = str) -> np.ndarray:
        source = runsja[run_number]['target'] if detector[0] != 'G' else runsja[run_number]['target_GV']

        energies, efficiencies = [], []
        for key in lit_dict:  
            litstr = f'lit{source}' if detector != 'L' else f'lit{source}_labr'
            if key == litstr:
                for subkey in lit_dict[key]:
                    if float(lit_dict[key][subkey]['eff']) > 0.5:
                        energies.append(lit_dict[key][subkey]['en'])
                        efficiencies.append(lit_dict[key][subkey]['eff'])
            
        return np.array(energies), np.array(efficiencies)  




    def get_eff_factor(self, run_number: int, detector: str) -> UArrayWrapper:
        '''
        Get the factor kappa relevant for absolute efficiency determination. Eff_abs = Eff_rel / kappa. 
        The kappa factor is given by the product of measurement time and activity. 
        The activity is determined by the decay law, based on the life time and the initially measured activity A0
        '''
        source = runsja[run_number]['target'] if detector[0] != 'G' else runsja[run_number]['target_GV']
        run_date = runsja[run_number]['start']
        run_dur = time_to_secs(str(runsja[run_number]['stop'] - runsja[run_number]['start']))


        a0 = activities[source]['A0'] * 37000 # convert uCi to Bq
        meas_date = activities[source]['date']
        half_life = activities[source]['half-life'] * (24 * 3600)


        timediff_meas = time_to_secs(str(run_date - meas_date))


        

        kappa = run_dur * a0.f * exp( - timediff_meas * np.log(2)/ (half_life.f))


        return UArrayWrapper(kappa)
    
    




    def get_effkal_source(self, detector: str, source : str, tolerance: int = 5 ) -> tuple:
        # find all the runs belonging to a source measurement
        run_list = []
        for run, src in runsja.items():

            targ = src['target_GV'] if detector[0] == 'G' else src['target']

            
            if targ == source and src['typ'] == 'effcal':
                run_list.append(run)

        diff = tolerance


        en_array, eff_val, eff_err = [], [], []

        

        lit_array_en, lit_array_eff = self.get_lit_energies(run_list[0], detector)
        # print(lit_array_en)

        real_runs = []
        for run in run_list:
            try:
                en, vol = self.get_peak_data(run, detector)
                real_runs.append(run)
            except FileNotFoundError:
                # print(f'No fits for run {run}. Skipping this run.')
                continue

        for idx, liten in enumerate(lit_array_en):
            # source = runsja['high'][run]['target']

            eff_det = []
            for idx_run, run in enumerate(real_runs):
                en, vol = self.get_peak_data(run, detector)
                idx_lit_wrong, idx_det = match_arrays([liten], en.n, diff)



                if idx_det != []:                                
                    en_det_run = en[idx_det]

                    kappa = self.get_eff_factor(run, detector)


                    eff = vol[idx_det].f / (lit_array_eff[idx] * kappa.f) * 100


                    eff_det.append(UArrayWrapper(eff))# because branching ratios were given relative to 100 in the input file

            if eff_det != []:
                en_array.append(liten)
                eff_val.append(UArrayWrapper.weighted_mean(eff_det).n)
                eff_err.append(UArrayWrapper.weighted_mean(eff_det).s)

        eff_array = UArrayWrapper(eff_val, eff_err)

        return np.array(en_array), eff_array  


    def get_sim_eff(self, detector: str) -> tuple:
        if detector in ['1', '3', 'B2', 'B4']:
            eff = np.sum([self.fep_cnts[detector + f'_E{j}'] for j in range(1, 5)], axis = 0) / self.statistics
        else:
            eff = self.fep_cnts[detector] / self.statistics


        def make_spline(x_data, y_data)-> np.ndarray:
            spline= splrep(x_data, y_data, k = 3, s = 0.0000001)
            return BSpline(*spline)(x_data)


        ens_interp = np.arange(0, 12000, 1)
        eff = make_spline(ens_interp, np.interp(ens_interp, self.energies, eff))



        return ens_interp, eff
    
