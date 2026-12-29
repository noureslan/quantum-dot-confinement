# The blended hole, step by step

**Result:** the lowest hole level has E = K φ² / (m_heavy R²) with φ = 4.616. A simple particle of mass **0.526** has the same energy. The model uses 0.53.

`K` is ħ²/2m₀. Masses are in free-electron masses. Labels are those of [model.md](model.md).

## 1. Starting point

The hole has an inner spin of 3/2, called **J**. In a cubic solid, treated as the same in all directions, its energy operator is [R]

H = K [ (γ₁ + 5γ/2) k² − 2γ (k·J)² ]

- γ₁ = 2.04 and γ = 0.58 are the best fit of Norris and Bawendi (1996), p. 16342. [R]
- The form is Eq. 2, p. 2, of [Semina et al. (2023)](https://arxiv.org/pdf/2310.15876), who take it from Luttinger. "The same in all directions" means γ₂ = γ₃ = γ. [R]

## 2. Two masses in the solid [C]

Along the direction of motion, J is ±3/2 or ±1/2, so (k·J)² is 9k²/4 or k²/4.

- **Heavy hole (±3/2):** H = K(γ₁ − 2γ)k², so m_heavy = 1/(γ₁ − 2γ) = 1.136
- **Light hole (±1/2):** H = K(γ₁ + 2γ)k², so m_light = 1/(γ₁ + 2γ) = 0.3125

Norris and Bawendi print 1.14 and 0.31, the same numbers rounded. The ratio β = m_light/m_heavy is 0.275. They print 0.28.

## 3. Which waves mix [C]

Write H = K k² (γ₁ − 2γM), where M = (k̂·J)² − 5/4 and k̂ is the direction of k. M is +1 for the heavy hole and −1 for the light hole, so M² = 1.

In a sphere, only the total of the orbital motion L and the spin J is fixed. For a total of 3/2 with even L, two waves are possible: L = 0 and L = 2. In this pair, M is a 2 × 2 table:

- M₀₀ = 0. For L = 0 every direction is equally likely, and the average of (k̂·J)² is J(J+1)/3 = 5/4.
- M² = 1 then requires |M₀₂| = 1, and that requires M₂₂ = 0.

So M only connects L = 0 with L = 2, and with full strength. Its two solutions contain equal amounts of both, with opposite signs. One is the heavy hole and the other the light hole:

- Heavy: ( j₀(k_h r), j₂(k_h r) )
- Light: ( j₀(k_l r), −j₂(k_l r) )

Here j₀ and j₂ are the spherical Bessel functions, the waves of a free particle with L = 0 and L = 2. Swapping both signs changes nothing below.

## 4. The wall [C]

Both kinds of hole have the same energy, so k_l = √β k_h. A wave from either kind alone cannot be zero at the wall in both parts. A mixture can:

- j₀(k_h R) + c j₀(k_l R) = 0
- j₂(k_h R) − c j₂(k_l R) = 0

Removing c, with φ = k_h R:

**j₀(φ) j₂(√β φ) + j₂(φ) j₀(√β φ) = 0**

An automatic reading of Efros et al. (1996), Eq. 4, p. 4844, gives the same equation. [S] It is derived here, so nothing depends on that reading.

## 5. The lowest root [C]

For φ below π every factor is positive, so there is no root there. At the first zero of j₂, φ = 5.763, the left side is negative. The first root lies between, at **φ = 4.616** for β = 0.275.

If both masses are equal, β = 1 and the root is π. That is the simple particle.

## 6. The equivalent mass [C]

A simple particle of mass m has E = Kπ²/(mR²). Setting the two energies equal gives

m = m_heavy (π/φ)² = 1.136 × (3.1416/4.616)² = **0.526**

With the rounded values 1.14 and 0.28 the result is 0.534. The model uses 0.53, and either end changes the smallest dot by less than 0.003 eV.

## 7. The second way

`tests/hole_in_3d.py` starts from step 1 and skips steps 2 to 6. It works in x, y and z, and lets the computer find the lowest wave. It uses no Bessel function and never separates heavy from light holes.

| | Derivation | Second way |
| --- | --- | --- |
| Lowest level, in ħ²/2m₀R² | 18.7490 | 18.7490 |
| Number of states at that level | 4, as expected for a total of 3/2 | 4 |
| Lowest level for equal masses, γ₁ = 1 and γ = 0 | π² = 9.8696 | 9.8696 |

The lowest level with the opposite symmetry is higher, at 21.77, so 18.75 is the true ground state of this model.

## 8. What the simple mass leaves out [C]

| Left out | Effect on the dots |
| --- | --- |
| The third hole band, 0.42 eV away | Lowers the level by 0.004 eV or less |
| The real shape of the hole, 95% L = 0 and 5% L = 2, slightly closer to the centre | Strengthens the attraction, lowering the energy by 0.002 to 0.012 eV |

Both are smaller than the 0.03 eV that counts as a tie. A soft wall for the hole is not covered here. It is a separate test in [breaks.md](breaks.md).

## 9. A check with other numbers

[Fu, Wang and Zunger (1998)](https://www.colorado.edu/faculty/zunger-matter-by-design/sites/default/files/attached-files/334.pdf), Table I, p. 9976, calculate γ₁ = 2.52 and γ = 0.83 for zincblende CdSe from the solid, without fitting any dot. [R] The same steps then give a mass of **0.457** [C]. So the range has a sourced lower end that does not depend on Norris and Bawendi.

Their Table II, same page, also shows what the old 0.45 is: the measured mass of the top hole band for motion across the crystal axis, 0.45 ± 0.09. Along the axis it is above 1. [S, they quote it] So 0.45 describes one direction in the solid, and it is close to this result partly by luck.

## Limits

- The derivation is exact, but it cannot be better than γ₁ and γ. The main pair comes from a fit to measured dots.
- The upper end of the range, 0.63, still has no source. It follows from 1.66 and 0.41, a pair I have not traced.
