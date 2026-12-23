# Infinite spherical well

Lowest state of a particle of mass $m$ in a sphere of radius $R$. Inside, $V = 0$ and $\psi$ depends only on $r$:

$$-\frac{\hbar^2}{2m}\frac{1}{r^2}\frac{d}{dr}\left(r^2\frac{d\psi}{dr}\right) = E\psi$$

**1. Substitute** $\psi = u/r$. Then $r^2\psi' = ru' - u$, whose derivative is $ru''$, so

$$-\frac{\hbar^2}{2m}\frac{d^2u}{dr^2} = Eu$$

**2. General solution,** with $k^2 = 2mE/\hbar^2$:

$$u(r) = A\sin(kr) + B\cos(kr)$$

**3. At the centre,** $\psi = u/r$ must stay finite, so $u(0) = 0$ and $B = 0$.

**4. At the wall,** $u(R) = 0$, so $\sin(kR) = 0$ and $kR = n\pi$ with $n = 1, 2, 3, \dots$

**5. Lowest energy,** with $n = 1$:

$$E = \frac{\hbar^2\pi^2}{2mR^2}$$

For $m = 0.13\,m_0$ and $R = 2$ nm this gives 0.72 eV. The energy grows as $1/R^2$ because a smaller sphere forces a shorter wavelength.

# Finite wall

For a wall of height $V$, mass $m$ inside and $M$ outside:

$$u = \sin(kr) \ \text{inside}, \qquad u = Ce^{-qr} \ \text{outside}$$

$$k^2 = \frac{2mE}{\hbar^2}, \qquad q^2 = \frac{2M(V - E)}{\hbar^2}$$

Keeping $\psi$ and $\frac{1}{m}\frac{d\psi}{dr}$ continuous at $r = R$ gives

$$kR\cot(kR) = 1 - \frac{m}{M}(1 + qR)$$

This is solved for $E$ in `finite_well_exact`.

# Varying mass

With $m(E) = m_e(1 + E/E_g)$ and infinite walls, let $E_0$ be the constant-mass energy. Then $E(1 + E/E_g) = E_0$, so

$$E = \frac{E_g}{2}\left(\sqrt{1 + \frac{4E_0}{E_g}} - 1\right)$$

The tests use this to check the iteration.
