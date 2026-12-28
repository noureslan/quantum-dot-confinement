# Outside check 1: compute these from the physics, with your own code

Units: eV, nm, free-electron masses. Use CODATA constants. Give 6 decimals.

A particle sits in a sphere of radius R. Inside, the potential is 0 and the mass is m. Outside, the potential is V and the mass is M. The full wave psi and (1/mass) dpsi/dr are continuous at R. Find the lowest level without angular motion.

"Growing mass" means the inside mass is m(E) = m (1 + E/1.74), with E the level itself. Then the outside mass stays M.

Levels (level, or "none" if there is no bound state):
 L1 R=1.35 m=0.13 V=2.63 M=1      L2 same, growing mass
 L3 R=2.55 m=0.13 V=2.63 M=1      L4 same, growing mass
 L5 R=1.35 m=0.13 V=0.60 M=0.13   L6 same, growing mass
 L7 R=1.90 m=0.11 V=8.90 M=1      L8 same, growing mass
 L9 R=1.35 m=0.13 V=8.90 M=0.13   L10 R=1.0 m=0.13 V=0.60 M=0.13
 L11 R=1.35 m=0.13 V infinite, growing mass
 L12 R=1.00 m=0.13 V=0.10 M=1     L13 R=1.20 m=0.13 V=0.07 M=1

Probability of finding the particle outside: P1 for L1, P4 for L4, P5 for L5.

Attraction: hole = particle in a sphere with an infinite wall (lowest level), electron = the state named. Compute f = average of R / |r_e - r_h|. F1 for the electron of L1, F4 for L4, F5 for L5, F0 for an infinite electron wall.

Full energies for diameter D: E = 1.74 + E_electron + E_hole - f * (e^2/4 pi eps0) / (eps R) + P.
Hole: infinite wall, mass 0.53. Electron: m=0.13, V=2.63, M=1. eps = 9.7.
 "Common": f is the F0 value and P = 0. "Full": f follows the electron, and P is the third (polarization) term of Brus, J. Chem. Phys. 80, 4403 (1984), Eq. 12 with alpha_n of Eq. 4, both particles in their infinite-wall state, inside permittivity 9.7, outside permittivity 2.0. Sum enough terms for 5 decimals.
 T1 D=2.7 common constant mass   T2 D=2.7 common growing mass (electron only)
 T3 D=2.7 full constant mass     T4 D=5.1 full growing mass
 T5 D=3.8 common, infinite electron wall, growing mass

Paper: https://www.fkit.unizg.hr/_download/repository/Brus_LE_1984.pdf (Eq. 4 on p. 4404-4405, Eq. 12 on p. 4405; a copy is /root/src/brus.pdf).
