import numpy as np
import uncertainties.unumpy as unp
from uncertainties import ufloat
import re
import os
import xml.etree.ElementTree as ET
from functools import reduce
import matplotlib.pyplot as plt
from src.common.setup import get_params_det
import uproot


def get_cal_params(path: str, detector: str) -> list: 
    with open(path, "r") as f:
        for line in f:
            if detector in line:
                return list(map(float, line.split(":")[1].split()))
    return None  

def linear(x: np.ndarray, param0: float, param1: float) -> np.ndarray:
    return param1* x + param0

def alinear(x: np.ndarray, param0: float, param1: float) -> np.ndarray: 
    return (x-param0)/param1


def parab(x: np.ndarray, param0: float, param1: float, param2: float) -> np.ndarray:
    return param0 + param1 * x + param2 * x ** 2

def read_input_file(file_path):
    data = []
    with open(file_path, "r") as f:
        for line in f:
            if line.startswith("#") or not line.strip():
                continue  
            
            parts = line.split(",")  
            parsed = []

            for p in parts:
                try:
                    val, err = map(float, p.split("+/-")) 
                    parsed.append(ufloat(val, err))
                except:
                    parsed.append(float(p))

            data.append(parsed)

    data = UArrayWrapper(data)

    uarray_columns = [UArrayWrapper(data[:, i].n, data[:, i].s) for i in range(data.n.shape[1])]

    return uarray_columns

def find_dirs_by_energy(directory: str, energy: str):
    matching_dirs = []


    energy_pattern = re.compile(rf"{re.escape(str(energy))}\s*MeV?", re.IGNORECASE)
    
    for item in os.listdir(directory):
        item_path = os.path.join(directory, item)
        if os.path.isdir(item_path) and energy_pattern.search(item):
            matching_dirs.append(item)

    if matching_dirs == []:
        return []
    else:
        return matching_dirs[0]

def match_arrays2(en_1, val_1, en_2, val_2, tolerance):

    en_1_vals = en_1.n
    en_2_vals = en_2.n

    common_indices_1 = []
    common_indices_2 = []

    for i, e1 in enumerate(en_1_vals):
        diff = np.abs(en_2_vals - e1)
        if np.any(diff <= tolerance):
            idx = np.argmin(diff) 
            common_indices_1.append(i)
            common_indices_2.append(idx)

    if not common_indices_1 or not common_indices_2:
        return None, None, None

    en_common = UArrayWrapper(en_1.n[common_indices_1], en_1.s[common_indices_1])
    val_1_common = UArrayWrapper(val_1.n[common_indices_1], val_1.s[common_indices_1])
    val_2_common = UArrayWrapper(val_2.n[common_indices_2], val_2.s[common_indices_2])

    return en_common, val_1_common, val_2_common


def match_arrays(en_1, en_2,  tolerance):

    en_1_vals = en_1
    en_2_vals = en_2

    common_indices_1 = []
    common_indices_2 = []

    for i, e1 in enumerate(en_1_vals):
        diff = np.abs(en_2_vals - e1)
        if np.any(diff <= tolerance):
            idx = np.argmin(diff) 
            common_indices_1.append(i)
            common_indices_2.append(idx)

    return common_indices_1, common_indices_2


class dipole_states:
    def __init__(self, energy, w, cs, br_sum, be1):
        self.en = energy
        self.w = w
        self.cs = cs 
        self.br_sum = br_sum
        self.be1 = be1

    def idx(self, index):
        return dipole_states(
            self.en[index],
            self.w[index],
            self.cs[index],
            self.br_sum[index], 
            self.be1[index]
        )
    from functools import reduce

    @classmethod
    def merge(cls, states_list):
        if not states_list:
            raise ValueError("list is empty sucka")

        def merge_two(x, y):
            return cls(
                energy = x.en.merge(y.en),
                w = x.w.merge(y.w),
                cs = x.cs.merge(y.cs),
                br_sum = x.br_sum.merge(y.br_sum),
                be1 = x.be1.merge(y.be1),
            )

        return reduce(merge_two, states_list)



class branching_transition:
    def __init__(self, ex, eg, jf, brat):
        self.ex = ex
        self.eg = eg 
        self.jf = jf
        self.brat = brat

    def idx(self, index):
        return branching_transition(
            ex = self.ex[index],
            eg = self.eg[index],
            jf = self.jf[index],
            brat = self.brat[index]
        )


def find_matching_indices(E: float, Fremd: float , tolerance: int)->tuple[np.ndarray, np.ndarray]:
    difference_matrix = np.subtract.outer(unp.nominal_values(E), unp.nominal_values(Fremd))
    matrix = difference_matrix.astype(int)
    are = np.argwhere((matrix <=tolerance) & (matrix >=-tolerance) )
    return are.T[0],are.T[1]

def linear(x,b,m):
    return m*x+b

def parabola(x, a, b, c):
    return a + b * x + c * x * x

def aparabola(y, a, b, c):
    # Berechne Diskriminante
    discriminant = b**2 - 4 * c * (a - y)
    
    if np.any(discriminant < 0):
        raise ValueError("No real solution for this y (discriminant < 0)")
    
    sqrt_disc = np.sqrt(discriminant)
    
    # Zwei Lösungen für x
    x1 = (-b + sqrt_disc) / (2 * c)
    x2 = (-b - sqrt_disc) / (2 * c)

    # Optional: nur die physikalisch sinnvolle Lösung zurückgeben
    return x1


def alinear(x: float, b: float, m: float)-> float:
    return (x - b)/m 

def parser_hdtv(file): #outputs sorted uarrays of channels, energy, volume and width as determined by hdtv
    tree = ET.parse(f'{file}')

    root = tree.getroot()

    ChPos=unp.uarray([float(elem[0][0][0].text) for elem in root.iter() if elem.tag=='peak'],
    [float(elem[0][0][1].text) for elem in root.iter() if elem.tag=='peak'])
    EPos=unp.uarray([float(elem[1][0][0].text) for elem in root.iter() if elem.tag=='peak'],
    [float(elem[1][0][1].text) for elem in root.iter() if elem.tag=='peak'])
    Vol=unp.uarray([float(elem[1][-2][0].text) for elem in root.iter() if elem.tag=='peak'],
    [float(elem[1][-2][1].text) for elem in root.iter() if elem.tag=='peak'])
    Wid=unp.uarray([float(elem[1][-1][0].text) for elem in root.iter() if elem.tag=='peak'],
    [float(elem[1][-1][1].text) for elem in root.iter() if elem.tag=='peak'])

    EPos_s=sorted(EPos)
    ChPos_s=sorted(ChPos)
    Vol_s=[x for _, x in sorted(zip(EPos, Vol), key=lambda pair: pair[0])]
    Wid_s=[x for _, x in sorted(zip(EPos, Wid), key=lambda pair: pair[0])]

    return ChPos_s,EPos_s,Vol_s,Wid_s

class UArrayWrapper:

    def __init__(self, nominal_values, std_devs=None):
        if std_devs is None:
            # Falls bereits ein UArrayWrapper, uarray oder ufloat übergeben wurde
            if isinstance(nominal_values, UArrayWrapper):
                self._f = nominal_values._f
            else:
                self._f = np.asarray(nominal_values)
        else:
            n = np.asarray(nominal_values)
            s = np.asarray(std_devs)
            if n.ndim == 0:
                self._f = ufloat(float(n), float(s))
            else:
                self._f = unp.uarray(n, s)

    # Die Properties n und s werden jetzt dynamisch aus _f abgeleitet
    @property
    def f(self):
        return self._f

    @property
    def n(self):
        return unp.nominal_values(self._f)

    @property
    def s(self):
        return unp.std_devs(self._f)

    # Arithmetische Operationen (erhalten jetzt die Korrelationen!)
    def __truediv__(self, other):
        other_f = other._f if isinstance(other, UArrayWrapper) else other
        return UArrayWrapper(self._f / other_f)

    def __rtruediv__(self, other):
        return UArrayWrapper(other / self._f)

    def __mul__(self, other):
        other_f = other._f if isinstance(other, UArrayWrapper) else other
        return UArrayWrapper(self._f * other_f)

    def __rmul__(self, other):
        return self.__mul__(other)

    def __add__(self, other):
        other_f = other._f if isinstance(other, UArrayWrapper) else other
        return UArrayWrapper(self._f + other_f)

    def __radd__(self, other):
        return self.__add__(other)

    def __sub__(self, other):
        other_f = other._f if isinstance(other, UArrayWrapper) else other
        return UArrayWrapper(self._f - other_f)

    def __rsub__(self, other):
        return UArrayWrapper(other - self._f)

    def __getitem__(self, index):
        return UArrayWrapper(self._f[index])

    def __len__(self):
        return len(self._f)



    def merge(self, other):
        merged_n = np.concatenate([self.n, other.n])
        merged_s = np.concatenate([self.s, other.s])

        sorted_indices = np.argsort(merged_n)  

        return UArrayWrapper(merged_n[sorted_indices], merged_s[sorted_indices])

    @classmethod
    def merger(cls, wrapper_list):
        if not wrapper_list:
            raise ValueError("list is empty sucka")

        def merge_two(x, y):
            merged_n = np.concatenate([x.n, y.n])
            merged_s = np.concatenate([x.s, y.s])
            sorted_indices = np.argsort(merged_n)
            return cls(merged_n[sorted_indices], merged_s[sorted_indices])

        return reduce(merge_two, wrapper_list)

    def append(self, other):
        appended_n = np.concatenate([self.n, other.n])
        appended_s = np.concatenate([self.s, other.s])
        return UArrayWrapper(appended_n, appended_s)

    def __getitem__(self, index):
        return UArrayWrapper(self.n[index], self.s[index])

    def __setitem__(self, index, value):
        if isinstance(value, UArrayWrapper):
            self.n[index] = value.n
            self.s[index] = value.s
        elif isinstance(value, ufloat):
            self.n[index] = value.nominal_value
            self.s[index] = value.std_dev
        elif isinstance(value, tuple) and len(value) == 2:
            self.n[index], self.s[index] = value
        else:
            raise TypeError("Unsupported value type for assignment")
    
    @staticmethod
    def merge_list(wrapper_list):
        if not wrapper_list:
            raise ValueError("Wrapper list is empty")

        all_n = np.concatenate([np.atleast_1d(w.n) for w in wrapper_list])
        all_s = np.concatenate([np.atleast_1d(w.s) for w in wrapper_list])
        return UArrayWrapper(all_n, all_s)

    @staticmethod
    def weighted_mean(wrapper_list):
        all_n = np.array([w.n for w in wrapper_list])
        all_s = np.array([w.s for w in wrapper_list])

        zero_mask = all_s == 0
        if np.any(zero_mask):
            zero_values = all_n[zero_mask]
            if len(zero_values) == 1:
                return UArrayWrapper(zero_values[0], 0.0)
            else:
                return UArrayWrapper(np.mean(zero_values), 0.0)

        mask = all_s > 0
        if not np.any(mask):
            return UArrayWrapper(np.nan, np.nan) 

        all_n = all_n[mask]
        all_s = all_s[mask]

        weights = 1 / (all_s ** 2)
        weighted_avg = np.sum(all_n * weights) / np.sum(weights)
        weighted_std = np.sqrt(1 / np.sum(weights))

        return UArrayWrapper(weighted_avg, weighted_std)

    @staticmethod
    def weighted_mean_elementwise(*wrappers):
        if len(wrappers) < 2:
            raise ValueError("Not a UArrayWrapper object")
        # Prüfen, ob alle gleiche Länge haben
        lengths = [len(w.n) for w in wrappers]
        if len(set(lengths)) != 1:
            raise ValueError("Not the same lengths")

        all_n = np.stack([w.n for w in wrappers], axis=0)
        all_s = np.stack([w.s for w in wrappers], axis=0)

        zero_mask = all_s == 0
        all_n_masked = np.where(zero_mask, np.nan, all_n)
        all_s_masked = np.where(zero_mask, np.nan, all_s)

        weights = 1 / (all_s_masked ** 2)
        weights = np.where(np.isnan(weights), 0, weights) 

        # gewichteter Mittelwert
        weighted_avg = np.nansum(all_n_masked * weights, axis=0) / np.nansum(weights, axis=0)
        weighted_std = np.sqrt(1 / np.nansum(weights, axis=0))

        return UArrayWrapper(weighted_avg, weighted_std)


def get_error_band(func, x, params, cov, confidence=68.27, color='red', n_samples=1000,):
    samples = np.random.multivariate_normal(params, cov, size=n_samples)
    
    # Funktion für alle Parameter-Samples berechnen
    y_samples = np.array([func(x, *p) for p in samples])
    
    # Mittelwert & Konfidenzband berechnen
    lower = (100 - confidence) / 2
    upper = 100 - lower
    y_mean = np.mean(y_samples, axis=0)
    y_lower = np.percentile(y_samples, lower, axis=0)
    y_upper = np.percentile(y_samples, upper, axis=0)

    return y_lower, y_upper




"""Schiff-Formula for the energy distribution of thin-target bremsstrahlung"""

from numpy import arctan, log, sqrt
from numpy import e as eulers_number

mu = 0.5109989461  # Electron rest mass times c**2 in MeV
C = 183.0 / sqrt(eulers_number)
ALPHA = 0.0072973525693  # Fine structure constant
ELECTRON_CHARGE = 1.6021766208e-19  # Electron charge in Coulomb
ELECTRON_CHARGE_SQUARED = 2.5669699242381073e-38


def auxiliary_b(E, E0, k, Z):
    """Auxiliary function b
    
    Defined immediately below Eq. (3) in [1]
    """
    return 2.0 * E0 * E * Z ** (1.0 / 3.0) / (C * mu * k)


def auxiliary_M(x, E, E0, k, Z):
    """
    Auxiliary function M
    
    Eq. (2) in [1]
    """
    return 1.0 / (
        (mu * k / (2 * E0 * E)) ** 2 + (Z ** (1.0 / 3.0) / (C * (x * x + 1.0))) ** 2
    )


def schiff(k, E0, Z, e2=ELECTRON_CHARGE_SQUARED):
    """
    Energy distribution of thin-target bremsstrahlung
    
    This is an analytical expression for the energy spectrum of the bremsstrahlung
    emitted by an electron beam impinging on a thin target as derived by L.I. Schiff [1].
        
    [1] L.I. Schiff, Energy-Angle Distribution of Thin Target Bremsstrahlung,
    Phys. Rev. 83 (1951)
        
    Parameters
    ----------
    k: float
        Photon energy in MeV
    E0: float
        Energy of the electron beam in MeV
    Z: int
        Proton number of the target material
    e2: float
        Square of the electron charge. It appears squared (i.e. e**4) as a \
    global factor and can be used to scale the distribution.
    Returns
    -------
    float: Intensity of the spectrum at the energy E
    """

    #if not isinstance(Z, int):
     #   raise ValueError("Z must be an integer")
    if e2 < 0.0:
        raise ValueError("e2 must be >= 0")

    E = E0 - k
    b = auxiliary_b(E, E0, k, Z)
    b_squared = b * b
    inverse_b = 1.0 / b
    inverse_b_squared = inverse_b * inverse_b
    M0 = auxiliary_M(0.0, E, E0, k, Z)

    return (
        2.0 * Z * Z * ALPHA * (e2 / (mu)) ** 2 / k * (
            ((E0 * E0 + E * E) / (E0 * E0) - 2.0 * E / (3.0 * E0))
            * (log(M0) + 1.0 - 2.0 * inverse_b * arctan(b))
            + E / E0 * (
                2.0 * inverse_b_squared * log(1.0 + b_squared)
                + (4.0 * (2.0 - b_squared) / (3.0 * b_squared * b)) * arctan(b)
                - 2.66666666666 * inverse_b_squared + 0.22222222222
            )
        )
    )

u=931494.102
def Doppler(E, m, ang): 
    angu =  2*np.pi*ang/360

    return E - E * E * (1 - 2 * np.cos(angu)) / (2 * m * u)

def AntiDoppler(E, m, ang):
    angu =  2*np.pi*ang/360
    if isinstance(E, UArrayWrapper):
        return  UArrayWrapper(m * u * (1 - unp.sqrt(1 - 2 * E.f * (1 - 2 * np.cos(angu))/ ( m * u))) / (1- 2 * np.cos(angu)))
    else:
        return  m * u * (1 - unp.sqrt(1 - 2 * E * (1 - 2 * np.cos(angu))/ ( m * u))) / (1- 2 * np.cos(angu))


def getangle(detector: int)-> int:
    return 127 if detector%0 != 0 else 90


def match_within_tolerance(values, reference, tol=4):
    matched_indices = []
    ref_values = unp.nominal_values(reference)

    for v in values:
        v_val = float(unp.nominal_values(v))
        matches = np.where(np.abs(ref_values - v_val) <= tol)[0]
        if matches.size > 0:
            matched_indices.append(matches[0])  
        else:
            matched_indices.append(None) 
    return matched_indices

def match_lit(E, Fremd):
    difference_matrix = np.subtract.outer(E.n, Fremd.n)
    matrix = difference_matrix.astype(int)
    are = np.argwhere((matrix <1) & (matrix >-1) )
    return are.T[0],are.T[1]


from datetime import timedelta

def time_to_secs(timestr: str) -> int:

    if "day" in timestr:
        # Beispiel: "50 days, 0:16:17"
        days_part, time_part = timestr.split(", ")
        days = int(days_part.split()[0])
    else:
        # Kein "days"-Teil vorhanden
        days = 0
        time_part = timestr

    h, m, s = map(int, time_part.strip().split(":"))
    td = timedelta(days=days, hours=h, minutes=m, seconds=s)
    return int(td.total_seconds())

# function to determine a polynome and the inverse of it. works only accurately for degree 3 or more
import numpy as np
from scipy.interpolate import interp1d
from scipy.optimize import root_scalar
import numpy as np
from typing import List, Sequence

def _choose_root(roots: np.ndarray, prefer_positive: bool = True, x_hint: float | None = None):
    """
    Wähle aus komplexen roots die beste reelle Lösung aus:
      - nur reelle (Imag < tol) bleiben
      - wenn prefer_positive: priorisiere x > 0
      - wenn mehrere Kandidaten: wähle den, der x_hint am nächsten ist (wenn gegeben),
        sonst den kleinsten positiven, sonst denjenigen mit kleinster Imag-Anteil.
    """
    tol = 1e-8
    reals = np.array([r.real for r in roots if abs(r.imag) < tol])
    if reals.size == 0:
        # Keine rein reellen Wurzeln: versuche reale Teile als Fallback
        reals = roots.real

    # Filter positive wenn gewünscht
    if prefer_positive:
        pos = reals[reals > 0]
        if pos.size > 0:
            reals = pos

    # Wenn Hint vorhanden, wähle den nächsten
    if x_hint is not None:
        idx = np.argmin(np.abs(reals - x_hint))
        return float(reals[idx])

    # ansonsten wähle den kleinsten positiven oder, falls keine positive, denjenigen mit minimalem Betrag
    # (kleiner Betrag ist oft plausibel)
    idx = np.argmin(np.abs(reals))
    return float(reals[idx])

def poly(x: np.ndarray, params: Sequence[float], inv: bool,
         prefer_positive: bool = True) -> np.ndarray:
    """
    Evaluiere Polynom oder seine Inverse (für kleine Grade robust per Wurzelberechnung).

    params: Koeffizienten in der Reihenfolge [a_n, a_{n-1}, ..., a_0]
    grad: erwarteter Grad (nur zur Plausibilitätsprüfung)
    inv: wenn True -> berechne x so dass p(x) = y (y ist input array)
    prefer_positive: falls mehrere Lösungen, priorisiere x>0
    """
    params = np.asarray(params, dtype=float)

    p = np.poly1d(params)

    x_arr = np.atleast_1d(x).astype(float)

    if not inv:
        return p(x_arr)

    # Inverse: für jedes y numerisch die Wurzeln des Polynoms params - y = 0 bestimmen
    out = np.empty_like(x_arr, dtype=float)
    prev = None
    for i, y_target in enumerate(x_arr):
        # neue Koeffizienten: a_n ... (a_0 - y_target)
        coeffs = params.copy()
        coeffs[-1] = coeffs[-1] - float(y_target)
        roots = np.roots(coeffs)

        # als Hint: benutze vorheriges Ergebnis, damit Lösungskontinuität gegeben ist
        hint = float(prev) if prev is not None else None
        try:
            chosen = _choose_root(roots, prefer_positive=prefer_positive, x_hint=hint)
        except Exception:
            # Fallback: wähle die reellste Lösung
            reals = np.array([r.real for r in roots if abs(r.imag) < 1e-6])
            chosen = float(reals[0]) if reals.size > 0 else float(roots[0].real)

        out[i] = chosen
        prev = chosen

    return out


def axis_ticks( axis, size)->None:
    axes = axis

    # --- Styling für beide Achsen ---
    for ax in axes:
        # Spines schwarz machen
        for spine in ax.spines.values():
            spine.set_edgecolor('black')
            spine.set_linewidth(2)
        # Ticks schwarz machen
        ax.tick_params(color='black', width=1.5)
        # Major-Ticks nur nach innen auf allen 4 Seiten
        ax.tick_params(
            which='major',
            width=2,
            length=10,
            color='black',
            direction='in',
            top=True, bottom=True, left=True, right=True
        )
        # Minor-Ticks nur nach innen auf allen 4 Seiten
        ax.tick_params(
            which='minor',
            width=2,
            length=6,
            color='black',
            direction='in',
            top=True, bottom=True, left=True, right=True
    )
    
    plt.rcParams.update({
        "text.usetex": True,
        "font.family": "serif",
        "font.serif": ["Times"],
        "mathtext.fontset": "cm",
        "font.size": size
    })
    
import numpy as np
from scipy.optimize import minimize_scalar, root_scalar

def asymmetric_weighted_average(x, err_plus, err_minus):
    """
    Computes the uncertainty-weighted average for measurements with asymmetric errors
    using the variable-variance log-likelihood method.
    """
    x = np.asarray(x, dtype=float)
    ep = np.asarray(err_plus, dtype=float)
    em = np.asarray(err_minus, dtype=float)

    # Calculate parameterization terms
    s0 = (2.0 * ep * em) / (ep + em)
    s_prime = (ep - em) / (ep + em)

    def sigma_i(mu):
        return s0 + s_prime * (mu - x)

    def nll(mu):
        s = sigma_i(mu)
        # Avoid division by zero or negative variances
        if np.any(s <= 0):
            return 1e10
        return np.sum(((mu - x) / s)**2 + 2.0 * np.log(s / s0))

    # 1. Find optimal mean mu_hat
    # Initial estimate using standard symmetric weighting
    w_init = 1.0 / ((ep + em) / 2.0)**2
    mu_init = np.sum(x * w_init) / np.sum(w_init)
    
    res = minimize_scalar(nll, bracket=[mu_init - np.max(em), mu_init + np.max(ep)])
    mu_hat = res.x
    min_nll = res.fun

    # 2. Extract asymmetric errors via NLL = min_nll + 1
    def target_upper(mu):
        return nll(mu) - (min_nll + 1.0)

    def target_lower(mu):
        return nll(mu) - (min_nll + 1.0)

    # Search range based on symmetric estimate
    sigma_approx = 1.0 / np.sqrt(np.sum(w_init))
    
    err_upper = root_scalar(target_upper, bracket=[mu_hat, mu_hat + 5 * sigma_approx]).root - mu_hat
    err_lower = mu_hat - root_scalar(target_lower, bracket=[mu_hat - 5 * sigma_approx, mu_hat]).root

    return mu_hat, err_upper, err_lower

from src.common.setup import get_params_det
import uproot

def get_lt(runnr: int, detector: int):
    if int(detector[-1]) in [1, 3]:
        det_list = [f'{detector}E' + f'{leaf}' for leaf in [1, 2, 3, 4] ]

    else: 
        det_list = [f'{detector}']

    dt_arr, hit_arr = [], []

    for det in det_list:   
        ch_det = get_params_det(det)['ch']
        adc_det = get_params_det(det)['adc']

        for subrun in range(4, 6):
            with uproot.open(f'/d/d04-1/ag_pi/HIGS_KRF_2022/ana/scalers/run_to_{runnr:04d}_{subrun:04d}_scalers.root') as f:
                # print(f['h101;1'].keys())
                raw = f['h101;1'][f'ADC{adc_det}SCLRAW{ch_det}'].array(library = 'np')
                dt = f['h101;1'][f'ADC{adc_det}SCLDT{ch_det}'].array(library = 'np')
                hit = f['h101;1'][f'ADC{adc_det}SCLHIT{ch_det}'].array(library = 'np')

                raw_mean = np.mean(np.diff(raw[raw>0]))
                dt_mean = np.max(dt)
                hit_mean = np.mean(np.diff(hit[hit>0]))
                #
                # dt_arr.append(1 - dt_mean / raw_mean)
                if raw_mean > 0:
                    hit_arr.append(hit_mean / raw_mean)

    return np.mean(hit_arr)



def compute_hdi(linspa, pdf, cred_mass=0.68):

    integral = np.trapz(pdf, linspa)
    if integral <= 0 or not np.isfinite(integral):
        peak_idx = np.argmax(pdf)
        return linspa[peak_idx], linspa[peak_idx]

    dx = linspa[1] - linspa[0]
    pdf_norm = pdf / np.trapz(pdf, linspa)
    
    sorted_indices = np.argsort(pdf_norm)[::-1]
    sorted_pdf = pdf_norm[sorted_indices]
    
    cumulative_mass = np.cumsum(sorted_pdf) * dx
    
    inside_mask = cumulative_mass <= cred_mass
    
    hdi_indices = sorted_indices[inside_mask]
    hdi_min = np.min(linspa[hdi_indices])
    hdi_max = np.max(linspa[hdi_indices])
    
    return hdi_min, hdi_max