# Sources

## Experimental references

| Used for | Source |
| --- | --- |
| CdSe and CdTe sizing curves | W. W. Yu, L. Qu, W. Guo, X. Peng, *Chem. Mater.* 15, 2854 (2003) |
| Second CdSe sizing curve, given for 2 to 8 nm | J. Jasieniak et al., *J. Phys. Chem. C* 113, 19468 (2009) |
| Nine measured CdSe dots (`measurements.csv`) | N. Tiwari et al., *Nanomaterials* (2026), doi:10.3390/nano16140895, Tables 1 and 2 |

- The sizing curves are fits to data, not raw data. Yu et al. warn that their fits may be invalid outside the sizes they measured, but the text gives no numerical limits. The ranges used here (2 to 8 nm for CdSe, 3 to 7 nm for CdTe) are choices of this project.
- `diameter_nm` is the mass spectrometry and NMR size, calculated from the number of CdSe units and the bulk density. It does not use the two curves. `tem_diameter_nm` is the electron microscope size of the same sample; one sample has none.
- All nine energies, sizes and uncertainties were compared with an automated reading of the published tables on 23 December 2026 and agree. The sizes were also recalculated from the number of CdSe units and agree within 0.1 nm.

## Material constants

| Constant | CdSe | CdTe | Source |
| --- | --- | --- | --- |
| Band gap (eV) | 1.74 | 1.475 | CdSe: arXiv:cond-mat/0409221. CdTe: arXiv:1710.01376 |
| Electron mass | 0.13 | 0.096 | CdSe: Wheeler and Dimmock (1962). CdTe: bulk value quoted by Dremin et al., *Phys. Rev. B* 72, 195337 (2005), from Landolt-Börnstein |
| Hole mass | 0.45 | 0.40 | CdSe: Wheeler and Dimmock (1962). CdTe: chosen between the 0.37 and 0.48 that Dremin et al. use for quantum wells |
| Relative permittivity | 9.6 | 10.4 | CdSe: Madelung (2004). CdTe: arXiv:1710.01376, which gives no source for it |

**CdSe masses.** R. G. Wheeler and J. O. Dimmock, "Exciton Structure and Zeeman Effects in Cadmium Selenide", *Phys. Rev.* 125, 1805 (1962), doi:10.1103/PhysRev.125.1805. The numbers 0.13 and 0.45 were read in C. Lin et al., "Size-Dependent Exciton-Phonon Coupling in CdSe Nanocrystals through Resonance Raman Excitation Profile Analysis" (2015), which cites this paper for them. Only the abstract of the 1962 paper was seen, and it does not state the values, so check them in the full text.

**CdSe permittivity.** O. Madelung, *Semiconductors: Data Handbook* (Springer, 2004), as quoted by PVEducation (CdSe wurtzite page): 9.29 perpendicular and 10.16 parallel to the crystal axis. The average (2 x 9.29 + 10.16) / 3 = 9.6 is used.

**Other hole masses.** The same handbook, quoted on the same page, lists heavy-hole masses of 0.9, 1.7 and 2.14 depending on direction. `analysis.py` repeats the comparison with 0.9.

## Wall height

The wall height is half the difference between the band gap of the surrounding medium and that of the dot, as in arXiv:1710.01376. The gap of the medium is not well known, so three values are used: 5, 7 and 9 eV. A 5 eV gap for the capping layer appears in Pellegrini et al., "Finite depth square well model: applicability and limitations" (2005). The 7 and 9 eV values are assumptions of this project. No value was fitted.
