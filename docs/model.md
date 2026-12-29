# The model, written out

This page defines what the code calculates. Every line has a label.

| Label | Meaning |
| --- | --- |
| R | Read in the original source |
| S | Second-hand: another source quotes it, or it was only read automatically |
| C | Computed or derived here |
| I | Assumption |

Units: energies in eV, lengths in nm, masses in free-electron masses. `R` is the radius, half the diameter. `K` is ħ²/2m₀ and `C` is e²/4πε₀, both from the CODATA values in SciPy.

## Energy of a dot

**Eq. 1.** E = Eg + Ee + Eh − A + P

| Part | Meaning | Source |
| --- | --- | --- |
| Eg | Band gap of the solid | See the constants below |
| Ee, Eh | Level of the electron and of the hole | Eqs. 2 to 4 |
| A | Attraction between them | Eq. 5 |
| P | Polarization term | Eq. 6 |

The sum is Eq. 12 of Brus (1984), p. 4405. [R]

## Levels

**Eq. 2, hard wall.** E = K π² / (m R²). First term of Brus Eq. 12. [R]

**Eq. 3, finite wall.** The wave ψ and its slope divided by mass, (1/m) dψ/dr, are both continuous at the wall. [R] Chhabra et al. (1999), Eq. 12, and Norris and Bawendi (1996), Eq. 1, p. 16342. For the lowest level this gives [C]

(1 − x cot x) / m = (1 + y) / M

- x = kR with k² = m E / K, and x lies between 0 and π
- y = qR with q² = M (V − E) / K
- m is the mass inside, M the mass outside, V the wall height

If the left side is not larger than the right side when E = V, the electron is not held. The code then stops with "no bound state" and gives no number.

**Eq. 4, varying mass.** m(E) = m (1 + E/Eg), for the electron only. [I] It is a shorter form of Norris and Bawendi, Eq. 3. Up to 1.5 eV the two masses differ by at most 0.045 with these constants [C]. The fuller form is tested in [breaks.md](breaks.md).

**The hole** has a hard wall and one constant mass. That mass gives the energy of the lowest hole level. It does not describe the shape of the hole's wave. [C], derived and checked in [hole.md](hole.md).

## Attraction and polarization

**Eq. 5.** A = f C / (ε R), where f is the average of R/|re − rh|. [R] Brus Eq. 12 prints f = 1.8. The integral gives 1.786 [C], and Wang and Zunger (1996), Eq. 3, p. 9580, print 3.572 for the diameter, which is the same number [R].

**Eq. 6.** P = (C/R) Σ αn ⟨(r/R)²ⁿ⟩, with αn = (e − 1)(n + 1) / [ε (e n + n + 1)] and e = ε/εout. [R] Brus (1984), Eqs. 4 and 12. The average uses the hard-wall wave, as in Brus. For a leaking electron this is an approximation [I].

**Two ways to run it:**

- *Common*: f = 1.786 for every model and P = 0. The models then differ only in the electron, so the hole cancels when two models are compared.
- *Full*: f follows the leaking electron, and P is added.

## Four models

| Model | Electron wall | Electron mass |
| --- | --- | --- |
| simple | Hard | Constant |
| mass | Hard | Varying |
| wall | Finite | Constant |
| both | Finite | Varying |

## Constants

The code reads `data/constants.csv`. A test checks that this table agrees with it.

| Key | Value | Low | High | Label |
| --- | --- | --- | --- | --- |
| electron_mass | 0.13 | 0.11 | 0.13 | S |
| hole_mass | 0.53 | 0.45 | 0.63 | C |
| permittivity_static | 9.7 | 9.7 | 9.7 | S |
| permittivity_optical | 6.2 | 6.2 | 6.2 | S |
| gap_wurtzite | 1.74 | 1.74 | 1.76 | S |
| gap_zincblende | 1.74 | 1.66 | 1.74 | I |
| wall_height | 2.63 | 0.6 | 8.9 | I |
| outside_mass | 1.0 | 0.13 | 1.0 | I |
| outside_permittivity | 2.0 | 1.0 | 2.5 | I |
| gamma1 | 2.04 | 2.04 | 2.04 | R |
| gamma | 0.58 | 0.58 | 0.58 | R |
| coupling | 17.5 | 17.5 | 17.5 | R |
| split_off | 0.42 | 0.42 | 0.42 | R |

Sources and fallbacks are in the CSV file. Three numbers still have no source: the zincblende gap of 1.66, the hole mass of 0.63 and the permittivity outside the dot. Each is marked as a what-if value or an assumption.

## Complete parameter sets

| Name | Electron mass | Outside mass | Wall height | Label |
| --- | --- | --- | --- | --- |
| norris | 0.11 | 1.0 | 8.9 | R |
| laheld | 0.13 | 0.13 | 0.6 | S |
| own | 0.13 | 1.0 | 2.63 | I |

`own` is the name of my own set in the code and the tables. Its wall height is an assumption.

## Measured dots

Nine batches from Tiwari and Fedin (2026), Tables 1 and 2. [R] The file `data/tiwari_tables_as_printed.txt` holds the tables as copied by machine, and a test compares every number with it. The ± on size is the half-width of the mass peak, so it is mostly a spread of sizes.
