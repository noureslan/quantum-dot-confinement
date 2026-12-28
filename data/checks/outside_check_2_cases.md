# Outside check 2: repeat the main tables with your own code

Units eV, nm, free-electron masses. CODATA constants.

## Model

E = gap + E_e + E_h - A + P for a sphere of radius R = D/2.

- Hole: lowest s level, infinite wall, constant mass.
- Electron, four models: simple (infinite wall, constant mass m), mass (infinite wall, m(E) = m(1 + E/gap) with E the level itself), wall (finite wall V, outside mass M, psi and (1/m)psi' continuous, constant mass), both (finite wall and growing mass).
- A = f C/(eps R), C = e^2/(4 pi eps0), f = average of R/|r_e - r_h|, with the electron's own wave (the hole's wave is the infinite-wall one).
- P = third term of Brus (1984), J. Chem. Phys. 80, 4403, Eq. 12 with alpha_n of Eq. 4, both particles in infinite-wall states, outside permittivity 2.0.
- "Full": as above. "Common": f of the simple model for every model, and P = 0.

Reference: gap 1.74, hole mass 0.53.

Parameter sets (m, M, V): N = (0.11, 1.0, 8.9); L = (0.13, 0.13, 0.6); T = (0.13, 1.0, 2.63).

Dots: measurements.csv (nine, use diameter_nm and energy_eV) and blind_measurements.csv (five).

Error = predicted - measured. "Average" = mean of |error|, "signed" = mean of error. "Power" n = minus the slope of a straight-line fit of ln(E - 1.74) against ln(D), unweighted.

## Compute, as JSON answers.json

1. "table": for set in N, L, T; eps in 9.7, 6.2; run in common, full; model in simple, mass, wall, both: [average, signed, power] on the nine dots. Key "N|9.7|full|wall".
2. "measured_power": the power of the measured nine energies, and of the eight dots with a microscope size using tem_diameter_nm (key "ms9", "tem8").
3. "effect": for each set, smallest and largest over the nine dots of E_e(mass model) - E_e(wall model). Key "N": [min, max].
4. "flip": for m = 0.13 and M in 0.13, 0.5, 1.0: the wall height V at which E_e(mass) - E_e(wall) is zero, for the dot where that happens first and the dot where it happens last. Key "0.13": [lowest V, highest V].
5. "grid": all combinations of m = 0.13 with V = 13 values from 0.6 to 8.9 and M = 9 values from 0.13 to 1 (both equally spaced in the logarithm, ends included), hole mass = 7 values from 0.45 to 0.63 and eps = 6 values from 6.2 to 9.7 (both equally spaced), full run, nine dots. A model is "clearly best" if its average is smaller than every other model's by at least 0.03 eV; otherwise the combination is a tie. Report the number of combinations where each model is clearly best, the number of ties, the lowest and highest average per model, the lowest and highest power per model, and the number of combinations where average(mass) - average(wall) >= 0.03, and <= -0.03. Keys "best" {model: count, "tie": count}, "average" {model: [min, max]}, "power" {model: [min, max]}, "closer" {"wall": count, "mass": count}.
6. "blind": for each set, eps 9.7, full: the errors of the four models on the five dots. Key "N|wall": [5 numbers].
7. "kane": the electron level for m = 0.13 when the growing mass is replaced by 1/m(E) = 1/m + (17.5/3)[2/(1.74+E) + 1/(2.16+E) - 2/1.74 - 1/2.16]: D = 2.7, infinite wall; D = 2.7, V = 2.63, M = 1. Keys "hard", "finite".
