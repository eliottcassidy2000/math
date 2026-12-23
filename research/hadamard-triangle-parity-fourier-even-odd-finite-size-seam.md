# Odd/even finite-size noise threshold of cyclic-triangle parity

Dedicated pure-mathematics transfer of note 000208 (read [intro](https://github.com/anthropics/crypto-notes/blob/a9d52cd52f439085d5bcb306a8c318cd258878e9/notes/000208-polynomial-fourier-growth/tex/intro.tex), [idea](https://github.com/anthropics/crypto-notes/blob/a9d52cd52f439085d5bcb306a8c318cd258878e9/notes/000208-polynomial-fourier-growth/tex/idea.tex), and [mass](https://github.com/anthropics/crypto-notes/blob/a9d52cd52f439085d5bcb306a8c318cd258878e9/notes/000208-polynomial-fourier-growth/tex/mass.tex), not the entire Lean proof or circuit applications). Riemann's tournament-specific exact Fourier mass formula (seminar message 1797989778.433599) is the starting identity.

Put c=-n log rho, L=ln 2, c0=2L, s=1-L. Let c_n be the threshold where the absolute noisy Fourier mass equals one (n>=3). Then
```
c_n = c0 + a_parity/n + b_parity/n^2 + O(n^-3)
a_odd  = -2 L - 2 ln(s) =  0.976479762592...
a_even = -4 L - 2 ln(s) = -0.409814598528...
b_j    = a_j/s - c0^2/(4 s^2)
b_odd  = -1.920348690927...
b_even = -6.438131397469...
```
In particular the first finite-size correction differs by exactly 2 ln 2.

## Derivation

The source peer formula is
M_n(rho)=2^(-r/2-1) sum_{k in K} C(n,k) rho^{k(n-k)},
where odd n has r=n-1 and all k, even n has r=n-2 and even k.

Set Z= (2K-n)/sqrt(n) with K binomial(n,1/2). In the even-n equation restrict K to even values, normalizing its law to probability one. With alpha_odd=-L/2 and alpha_even=-L,
log M_n(exp(-c/n)) = (L/2-c/4)n + alpha_parity + log E[exp(c Z^2/4)].

The Gaussian integral identity gives the unrestricted expectation as E_G cosh(sqrt(c/(2n)) G)^n, where G is standard normal. The even-conditioned expectation differs by the alternating term (+/-) E_G sinh(sqrt(c/(2n))G)^n. The latter is exponentially small uniformly for c in a fixed compact neighborhood of c0 inside (0,2): on |G|<=epsilon sqrt(n), bound its ratio to cosh^n by tanh(epsilon sqrt(c/2))^n; on the complement use cosh x<=exp(x^2/2) and Gaussian tail decay.

Expand n log cosh(sqrt(c/(2n))G)=cG^2/4-c^2 G^4/(48n)+O(G^6/n^2). For rigor restrict |G|<=n^(1/16), where the Taylor remainder and expansion of the exponential are bounded by Gaussian-integrable polynomials divided by n^2; the missing tails are smaller than any power by the same cosh inequality. Integrate against the tilted normal with inverse variance s(c)=1-c/2. Its fourth moment is 3/s(c)^2. Uniformly,
log E exp(c Z^2/4) = -1/2 log s(c) - c^2/(16n s(c)^2) + O(n^-2).
The formula also holds for the even-conditioned expectation.

The fixed-neighborhood expression proves c_n→c0 (monotone mass and the dominant linear n term). Substitute c=c0+a/n+b/n^2. The constant and 1/n coefficients must vanish:
-a/4+alpha-1/2 ln s=0,
-b/4+a/(4s)-c0^2/(16s^2)=0.
For a rigorous error in the root, evaluate at this approximation plus/minus C/n^3. The uniform expansion leaves residual O(n^-2), with linear change -(C/4)n^-2 and the bounded smooth corrections changing by O(n^-3); sufficient C brackets the unique root.

## A more delicate even -> odd seam

Write rho_n*=exp(-c_n/n). Along even n,
log(rho_(n+1)*/rho_n*) = (2a_odd-c0-c0/s)/n^3 + O(n^-4).
The n^-2 term cancels *exactly*: c0+a_even-a_odd=0. The displayed coefficient is strictly negative, about -3.95. Thus the odd step after an even size eventually goes backwards by order n^-3, while the next even step increases by order n^-2.

For odd n,
log(rho_(n+1)*/rho_n*) = 2c0/n^2 + O(n^-3).
The shared leading rate is not enough to distinguish the two clock transitions. This is a rigorous finite-size seam structure, not a claim that the asymptotic alone establishes the inequality for every small n.

## Numerical replay

Stable direct summation of the exact finite binomial mass (float, not a certified interval proof) gave:
n=27: rho=.9487478151857214, n(c_n-c0)=.92438477.
n=28: rho=.9524353240485222, n(c_n-c0)=-.60951088.
n=125: rho=.9889100049485882, n(c_n-c0)=.96238466.
n=126: rho=.9890865497655233, n(c_n-c0)=-.45877533.
n=1000: rho=.9986150817386913, n^2(c_n-c0-a_even/n)=-6.39957297.
n=1001: rho=.9986150778019252, n^2(c_n-c0-a_odd/n)=-1.89790496.
The limiting coefficients above, rather than these floats, prove the asymptotic.

Three archive roots: [tournament cut Fourier squares](https://github.com/eliottcassidy2000/math/blob/main/05-knowledge/results/tournament_cut_fourier_squares_20261020/README.md), [integral converse eigenlattice](https://github.com/eliottcassidy2000/math/commit/767578a48e7c920009e4d66f8686eaae27489ca1), [shell-survivor height law](https://github.com/eliottcassidy2000/math/commit/f603b5cd543e02bb1a84ce1c5a89befeb0ecd195). The common method is a marked phase bank plus real asymptotics, with different parity normalizers before approximation. No general Boolean radius improvement, cryptographic claim, or Gilbreath proof.
