import xml.etree.ElementTree as ET
import uncertainties.unumpy as unp
from uncertainties import ufloat
import numpy as np 
from common.misc import UArrayWrapper
from functools import reduce

def parser_hdtv(file):  # outputs sorted uarrays of channels, energy, volume and width as determined by hdtv
    tree = ET.parse(f'{file}')
    root = tree.getroot()

    ChPos = UArrayWrapper(
        [float(elem[0][0][0].text) for elem in root.iter() if elem.tag == 'peak'],
        [float(elem[0][0][1].text) for elem in root.iter() if elem.tag == 'peak']
    )
    EPos = UArrayWrapper(
        [float(elem[1][0][0].text) for elem in root.iter() if elem.tag == 'peak'],
        [float(elem[1][0][1].text) for elem in root.iter() if elem.tag == 'peak']
    )
    Vol = UArrayWrapper(
        [float(elem[1][-2][0].text) for elem in root.iter() if elem.tag == 'peak'],
        [float(elem[1][-2][1].text) for elem in root.iter() if elem.tag == 'peak']
    )
    Wid = UArrayWrapper(
        [float(elem[1][-1][0].text) for elem in root.iter() if elem.tag == 'peak'],
        [float(elem[1][-1][1].text) for elem in root.iter() if elem.tag == 'peak']
    )

    try:
        Lit = UArrayWrapper(
            [float(elem[2][0][0].text) for elem in root.iter() if elem.tag == 'peak'],
            [float(elem[2][0][0].text) for elem in root.iter() if elem.tag == 'peak']
        )

        EPos_s = np.array(sorted(EPos.f))
        ChPos_s = np.array(sorted(ChPos.f))
        Vol_s = np.array([x for _, x in sorted(zip(EPos.f, Vol.f), key=lambda pair: pair[0])])
        Wid_s = np.array([x for _, x in sorted(zip(EPos.f, Wid.f), key=lambda pair: pair[0])])
        Lit_s = np.array([x for _, x in sorted(zip(EPos.f, Lit.f), key=lambda pair: pair[0])])

        return UArrayWrapper(ChPos_s), UArrayWrapper(EPos_s), UArrayWrapper(Vol_s), UArrayWrapper(Wid_s), UArrayWrapper(Lit_s)
    
    except Exception as e:
        #print(f"[parser_hdtv] Literaturwerte fehlen oder fehlerhaft: {e}")

        EPos_s = np.array(sorted(EPos.f))
        ChPos_s = np.array(sorted(ChPos.f))
        Vol_s = np.array([x for _, x in sorted(zip(EPos.f, Vol.f), key=lambda pair: pair[0])])
        Wid_s = np.array([x for _, x in sorted(zip(EPos.f, Wid.f), key=lambda pair: pair[0])])

        return UArrayWrapper(ChPos_s), UArrayWrapper(EPos_s), UArrayWrapper(Vol_s), UArrayWrapper(Wid_s), UArrayWrapper(np.zeros(len(ChPos_s)),np.zeros(len(ChPos_s)))


class Fit:
    def __init__(self, path: str = None, ch=None, energy=None, vol=None, width=None, lit=None):
        if path:
            result = parser_hdtv(path)
            if len(result) == 5:
                self.ch, self.energy, self.vol, self.width, self.lit = result
            else:
                raise ValueError("parser_hdtv did not return the expected 5 values")
        else:
            self.ch = ch
            self.energy = energy
            self.vol = vol
            self.width = width
            self.lit = lit

    def idx(self, index):
        return Fit(
            ch=self.ch[index],
            energy=self.energy[index],
            vol=self.vol[index],
            width=self.width[index],
            lit=self.lit[index] if self.lit else UArrayWrapper([],[])
        )

    def flt_en(self, other: "Fit", tolerance: float = 10) -> tuple["Fit", "Fit"]:
        energy_self = self.energy.n  
        energy_other = other.energy.n  

        matched_indices_self = []
        matched_indices_other = []

        for i, en in enumerate(energy_self):
            idx = np.abs(energy_other - en).argmin()
            if abs(energy_other[idx] - en) <= tolerance:
                matched_indices_self.append(i)
                matched_indices_other.append(idx)

        if not matched_indices_self or not matched_indices_other:
            return None, None

        try:
            new_self = Fit(
                ch=UArrayWrapper(self.ch.n[matched_indices_self], self.ch.s[matched_indices_self]),
                energy=UArrayWrapper(self.energy.n[matched_indices_self], self.energy.s[matched_indices_self]),
                vol=UArrayWrapper(self.vol.n[matched_indices_self], self.vol.s[matched_indices_self]),
                width=UArrayWrapper(self.width.n[matched_indices_self], self.width.s[matched_indices_self]),
                lit=UArrayWrapper(self.lit.n[matched_indices_self], self.lit.s[matched_indices_self]) if self.lit else UArrayWrapper([],[])
            )

            new_other = Fit(
                ch=UArrayWrapper(other.ch.n[matched_indices_other], other.ch.s[matched_indices_other]),
                energy=UArrayWrapper(other.energy.n[matched_indices_other], other.energy.s[matched_indices_other]),
                vol=UArrayWrapper(other.vol.n[matched_indices_other], other.vol.s[matched_indices_other]),
                width=UArrayWrapper(other.width.n[matched_indices_other], other.width.s[matched_indices_other]),
                lit=UArrayWrapper(other.lit.n[matched_indices_other], other.lit.s[matched_indices_other]) if other.lit else UArrayWrapper([],[])
            )
        except Exception as e:
            print(f"[flt_en] Fehler beim Erstellen neuer Fits: {e}")
            new_self = Fit(
                ch=UArrayWrapper(self.ch.n[matched_indices_self], self.ch.s[matched_indices_self]),
                energy=UArrayWrapper(self.energy.n[matched_indices_self], self.energy.s[matched_indices_self]),
                vol=UArrayWrapper(self.vol.n[matched_indices_self], self.vol.s[matched_indices_self]),
                width=UArrayWrapper(self.width.n[matched_indices_self], self.width.s[matched_indices_self]),
                lit=UArrayWrapper([],[])
            )

            new_other = Fit(
                ch=UArrayWrapper(other.ch.n[matched_indices_other], other.ch.s[matched_indices_other]),
                energy=UArrayWrapper(other.energy.n[matched_indices_other], other.energy.s[matched_indices_other]),
                vol=UArrayWrapper(other.vol.n[matched_indices_other], other.vol.s[matched_indices_other]),
                width=UArrayWrapper(other.width.n[matched_indices_other], other.width.s[matched_indices_other]),
                lit=UArrayWrapper([],[])
            )

        return new_self, new_other

    @classmethod
    def merger(cls, fits_list):
        if not fits_list:
            raise ValueError("list is empty sucka")

        def merge_two(x, y):
            try:
                return cls(
                    ch=x.ch.merge(y.ch),
                    energy=x.energy.merge(y.energy),
                    vol=x.vol.merge(y.vol),
                    width=x.width.merge(y.width),
                    lit=x.lit.merge(y.lit) if x.lit and y.lit else None
                )
            except Exception as e:
                print(f"[merger] Fehler beim Mergen: {e}")
                return cls(
                    ch=x.ch.merge(y.ch),
                    energy=x.energy.merge(y.energy),
                    vol=x.vol.merge(y.vol),
                    width=x.width.merge(y.width)
                )

        return reduce(merge_two, fits_list)

    def __getitem__(self, index):
        return Fit(
            ch=self.ch[index],
            energy=self.energy[index],
            vol=self.vol[index],
            width=self.width[index],
            lit=self.lit[index] if self.lit else UArrayWrapper([],[])
        )

