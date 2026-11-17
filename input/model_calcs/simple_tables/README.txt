88Sr simple numerical tables
============================
Whitespace-separated .dat files with comment headers (#), readable with numpy.loadtxt.
All NLDs are absolute LEVEL densities in MeV^-1, not normalized spin fractions
and not (2J+1)-weighted state densities. Energy is excitation energy in MeV;
spin is J (in units of hbar).

Folders: native, ld_1.0, talys_adjusted, each with ldmodel4 through ldmodel7.
4 = MSk7+Stat (equal parity by construction)
5 = BSk14+Comb
6 = D1M+Comb
7 = BSkG3+Comb

Each model/variant folder contains six files:
Sr88_nld_1minus.dat: energy_MeV nld_MeV^-1
Sr88_nld_1plus.dat:  energy_MeV nld_MeV^-1
Sr88_spin_6MeV.dat:  Spin NLD_neg_MeV^-1 NLD_pos_MeV^-1
Sr88_spin_8MeV.dat:  Spin NLD_neg_MeV^-1 NLD_pos_MeV^-1
Sr88_spin_10MeV.dat: Spin NLD_neg_MeV^-1 NLD_pos_MeV^-1
Sr88_spin_Sn.dat:    Spin NLD_neg_MeV^-1 NLD_pos_MeV^-1

Sn = 11.1128701 MeV (AME2020 mass pair, as in original extraction).
The threshold values retain the original interpolation of saved tables.
All energies and spins available in the original exports are retained,
including zeros and numerical floors. No additional interpolation, truncation,
correction or resonance normalization has been applied in this reformatting.
The three variants remain separate; TALYS-adjusted means actual TALYS output
using default installed tabulated p/c corrections, not a raw-table substitute.

Sources: ../nld_vs_energy.csv and ../spin_distributions.csv.
See ../README.txt and ../provenance_and_checks.json for original methods,
interpolation conventions, correction parameters, and source provenance.
Reproduce with: python ../export_simple_tables.py
