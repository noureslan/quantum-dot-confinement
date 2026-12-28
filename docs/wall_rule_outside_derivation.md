# Derivation
Units: c = hbar^2/2m0 = 0.0380998211 eV nm^2, e^2/4 pi eps0 = 1.4399645469 eV nm (CODATA via scipy).

1. l=0, u = r psi: inside u'' = -k^2 u, k^2 = m_in E/c; outside u'' = q^2 u, q^2 = M (V-E)/c. m_in = m, or m(1+E/1.74) for growing mass.
2. Regular at 0, decaying at infinity: u = A sin kr (r<R), u = B exp(-qr) (r>R).
3. psi'/psi = u'/u - 1/r. Continuity of psi and psi'/mass at R:
   (k cot kR - 1/R)/m_in = (-q - 1/R)/M, i.e. **kR cot kR = 1 - (m_in/M)(1 + qR)**.
4. Existence. A bound state appears at E=V, q=0. With k_V R = R sqrt(m_in(V) V/c), one exists iff k_V R > x0, where x0 is the root in (0,pi) of x0 cot x0 = 1 - m_in(V)/M. For equal masses x0 = pi/2; for m/M = 0.13, x0 = 0.616450. (For growing mass this is a sufficient condition; an energy scan was used as the actual test.)
5. Infinite wall: kR = pi, so m_in(E) E = c pi^2/R^2. Growing: E = (A/2)(sqrt(1+4E0/A)-1), A=1.74, E0 = constant-mass level.
6. P_out = O/(I+O), I = R/2 - sin(2kR)/(4k), O = sin^2(kR)/(2q) (plain |psi|^2 norm).
7. The angular average of 1/|r_e-r_h| for s states is 1/max(r_e,r_h), so f = R * double integral of u_e^2 u_h^2 / max(r_e,r_h), with u_h^2 = (2/R) sin^2(pi r/R) and the electron tail beyond R included.
8. Brus third term: P = (e^2/4 pi eps0 R) * sum_{n>=1} alpha_n <(r/R)^{2n}>, alpha_n = (e-1)(n+1)/[eps_in (e n + n + 1)], e = eps_in/eps_out = 4.85. Two particles times the 1/2 of Eq. 6 give factor 1. Sum = 0.056302011 (4000 terms).

Checks: levels by radial ODE integration (outward and inward, log-derivative match); f by 3D Monte Carlo, 4e6 pairs. Code: work/solve.py
