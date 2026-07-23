import numpy as np


m_e_c2 = 510998.9    # rest mass e- in eV
beta_x = 10.0 # in meters, assume beta function at the interaction point
r_col = 0.01905 / 2
L = 52.8 # distance from interaction point to collimator in meters


def sun_model(E_gamma, E_e0, lambda_L, sigma_gamma_percent, emittance_x, n_samples = 1000):
    '''
    Docstring for sun_model
    
    :param E_gamma: Array of gamma energies for which the integral shall be determined (in eV)
    :param E_e0: Electron energy (in eV)
    :param lambda_L: Laser wavelength (in m)
    :param sigma_gamma_percent: Relative energetic width of the electron beam (order 1e-3)
    :param emittance_x: Proportional to the electron beam emittance (order 1e-7)
    '''

    # E_ph_beam =  self.E_ph_beam * 1e6  # observed photon energy in eV
    gamma0 =  E_e0 / m_e_c2  # Lorentz factor
    sigma_gamma =  sigma_gamma_percent * gamma0  # absolute energy spread


    E_p = 1239.84 / (lambda_L * 1e9)  # photon energy in eV
    a = E_p / E_e0
            

    sigma_theta_x = np.sqrt(emittance_x / beta_x)
    E_max_approx = 4 * gamma0**2 * E_p / (1 + 4 * gamma0**2 * a)

    def mc_calc_integral(E_target):
        # Pull random points in the collimator (xc, yc) uniformly distributed
        r = r_col * np.sqrt(np.random.random(n_samples))
        phi = 2 * np.pi * np.random.random(n_samples)
        xc = r * np.cos(phi)
        yc = r * np.sin(phi)


        # Pull random angles theta_x from Gaussian distribution 
        rng = np.random.default_rng(42)
        white_noise = rng.standard_normal(n_samples) # Ein Array aus Zahlen
        theta_x_raw = white_noise # Umwandlung in PyTensor-Konstante
        sigma_theta_x = np.sqrt(emittance_x / beta_x)
        theta_x = (xc / L) + theta_x_raw * sigma_theta_x

        # theta_f² from Eq. 16 from Sun 
        theta_f2 = theta_x**2 + (yc/L)**2


        # gamma_bar from Eq. 16 from Sun
        term_A = 4 * E_p - E_target[:, None] * theta_f2[None, :] # dimensions sind (energiewerte, samples)
        gamma_bar = np.zeros(n_samples)


        sqrt_term = np.sqrt(1 + (np.clip(term_A, 1e-6, np.inf)) / (4 * a**2 * E_target[:, None]))
        gamma_bar = (2 * E_target[:, None] * a / np.clip(term_A, 1e-6, np.inf)) * (1 + sqrt_term)


        # Compton CS term (Klein-Nishina-artig)
        pre = gamma_bar / (1 + 2 * gamma_bar * a)
        KN = (1/4) * ( (4*gamma_bar**2*E_p)/(E_target[:, None]*(1+gamma_bar**2*theta_f2)) + 
                    (E_target[:, None]*(1+gamma_bar**2*theta_f2))/(4*gamma_bar**2*E_p) ) - \
            (gamma_bar**2 * theta_f2) / (1 + gamma_bar**2 * theta_f2)**2

        # Electron energy distribution (Gauß)
        weight = np.exp(-(gamma_bar - gamma0)**2 / (2 * sigma_gamma**2))
        # Average to get the spectrum value at E_target
        return np.mean(pre * KN * weight, axis = 1)
        

    # par, dpar = curve_fit(mc_calc_integral, E_targets, self.inc_beam_onlybeam / np.max(self.inc_beam_onlybeam))
    spectrum = mc_calc_integral(E_gamma * 1e3)
    return spectrum / np.max(spectrum)