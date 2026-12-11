# The projective orbit form is an exact local norm read at all places

A fixed coefficient menu preserves finite-place contents. With the natural logarithmic mean instead of the coefficient maximum at infinity, an even smaller geometric carrier preserves the input norm exactly. The carrier is the unpointed orbit *of lines*, not the vector orbit; this distinction matters.

Let K be a number field, V=K^R, and G a finite linear group of order d. Assume the finite-place lattice norms are G-invariant (e.g. choose a stable lattice, using lattice bases locally), and choose invariant Euclidean/Hermitian norms at the archimedean places. Use the ordinary modulus at each archimedean place, with the usual local weights for global height. For F≠0 form
```
P_F(Z) = product_(g in G) Z(gF),       Z in the dual space.
```
This homogeneous polynomial has invariant coefficient functions of F, of degree d. Its projective class records exactly the G-orbit of [F]: unique factorization recovers the linear factors up to rescaling, with multiplicities. Conversely changing F by a nonzero scalar or acting by G leaves the projective class unchanged. The form thus omits the T variable that the pointed joint orbit polynomial needs to recover actual vectors.

## Finite places

In a lattice basis the Gauss coefficient norm is multiplicative. To see it, scale each factor to have primitive coefficients, reduce, and use that the residue polynomial ring is a domain. Every linear factor has Gauss norm ||F||_v by stability, so `||P_F||_(Gauss,v)^(1/d)=||F||_v` at every finite place, including residue characteristics dividing d. There is no coefficient CRT and no selected prime bank.

## Infinity

On the complexified dual unit sphere take the unitary-invariant probability measure σ; at a real place also use the complexification. Put H_(R−1)=1+1/2+...+1/(R−1), with H₀=0. Unitary invariance gives
```
integral log |Z(F)| dσ(Z) = log ||F|| − H_(R−1)/2.
```
Indeed after rotation, |Z(F)|²/||F||² is Beta(1,R−1) for R>1; this follows by normalizing independent standard complex Gaussians. Its expected log is −H_(R−1), by differentiating the beta integral at exponent zero. For R=1 the variable is 1. The singularities are integrable. Add the logarithmic means of the d factors to get the exact identity
```
exp(H_(R−1)/2 + (1/d) integral log |P_F(Z)| dσ(Z)) = ||F||.
```
This is the elementary split-linear case of the spherical metric on forms; see [Bost–Gillet–Soulé, Heights of projective varieties](https://www.ams.org/journals/jams/1994-07-04/S0894-0347-1994-1260106-X/S0894-0347-1994-1260106-X.pdf).

Equip the projective orbit-form image with these fixed gauges (Gauss at finite places and the renormalized spherical geometric mean at infinity). They scale in the ordinary way with the form. Then its logarithmic height is **exactly d times** the corresponding point height, with no additive error. This identity is for the orbit-form metric, not the standard maximum-of-coefficients height. In an arithmetic section problem that insists on one scalar section evaluated at a fixed dual point, the step has not been made: such an evaluation can vanish, and even a fixed finite positive quadrature of logarithmic point evaluations has the same defect. For R≥2, a nonzero F can be chosen in the kernel of any quadrature node, making its term −∞. This is exact retention of a projective family and its height, not an absolute shtuka or a theorem on uniformly bounded scalar sections.

## Archive draws

- [Lee–Yang and Mahler measure](https://github.com/eliottcassidy2000/math/commit/4032cec5365dbb5edd89be854f4da72b2983081d): suggested taking a logarithmic mean of a factored polynomial instead of bounding the largest coefficient.
- [Platonic Gauss transfers and the Mittenpunkt norm](https://github.com/eliottcassidy2000/math/commit/5c6151d082dd47a1071d03cfabbbf7fc4a9bcd9d): suggested checking what the integral coordinate transfer preserves before changing norms at infinity.
- [Krawtchouk modes on a Hamming board](https://github.com/eliottcassidy2000/math/commit/c3b3f223d5de633b17d619d9ef150e0a21766cc9): suggested separating the invariant mean from the observed coordinates; here unitary invariance makes the one-factor mean depend only on radius.
