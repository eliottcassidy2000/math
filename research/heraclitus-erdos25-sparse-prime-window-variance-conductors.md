# Erdős #25: exact period-averaged variance for independent prime deletions

The [finite-block language](https://github.com/eliottcassidy2000/math/commit/90f74f37bcf4c7786e37850f9e48e81e06b50468) says why positive density gives no uniform lower bound. Here is an exact mean-square obstruction even after averaging over start positions. It applies to a narrower, independent-prime model than the overlapping envelope packets; their first-moment comparison does not supply the separate Fourier coefficients used here.

Let P be distinct primes with Σ 1/p finite, one forbidden class and a finite starting cutoff per prime (as in the [truncated model](https://www.ulam.ai/research/erdos25.pdf), use cutoff at least p). Put δ=∏(1−1/p), C_H(x)=the number of survivors in x+1,…,x+H, and V(H)=lim_{X→∞}X⁻¹Σ_{x≤X}(C_H(x)−δH)². If there are k primes and M is their product, then
```
(1/M) sum_{H=1}^M V(H) = (2^k δ − δ²)/6.
```
For infinite P the length-averaged variance tends to infinity. More precisely, at length cutoff L it is at least
```
δ²/12 * sum_{1<d≤L, d squarefree, p|d => p in P} prod_{p|d} (p+1)/(p−1).
```
With suitably fast-growing primes, liminf V(H)=0 despite this divergent Cesàro mean. None of this settles the general logarithmic-density question.

## Conductor decomposition

Take the compact group Ω=∏_{p∈P} Z/p, with Haar measure and the translation by the all-ones element. The survivor indicator f is the product of the individual allowed-class indicators. Finite-coordinate truncations converge in L² by the reciprocal tail. The same L² statistics hold for previous natural-start averages of a fixed-length window: a tail prime active before x+H has at most (X+H)/p+1≤2(X+H)/p positive hits there; fixed H and the summable tail bound disagreements. For a finite set of moduli CRT gives the Haar statistics and delayed starts affect only finitely many integers. This proves the limit defining V and equality to the compact model for each H.

A character of conductor d has absolute Fourier coefficient δ/∏_{p|d}(p−1); this follows by directly summing a nontrivial local character over all but the deleted residue. There is one such character per reduced fraction a/d. Thus
```
V(H) = δ² sum_{d>1} (prod_{p|d} (p−1)⁻²)
                      sum_{1≤a<d, gcd(a,d)=1} |sum_{j=1}^H exp(2πiaj/d)|².
```
The outer sum is over squarefree conductors supported on P, and the terms are nonnegative. Changing forbidden residues changes phases, not the variance. For each reduced a/d, the average of the squared inner sum over a complete period of H is (1/2)csc²(πa/d), by the geometric series. The identity Σ_{j=1}^{d−1}csc²(πj/d)=(d²−1)/3 follows by differentiating the cotangent multiplication formula and letting its argument tend to zero. Möbius inversion shows the reduced sum is J₂(d)/3. Thus the complete-period contribution at conductor d>1 is δ²∏_{p|d}(p+1)/(p−1)/6. Summing this over d|M, d>1 proves the finite formula. For d≤L at least half the first L lengths lie in full d-periods, giving the infinite lower bound. In particular even the single-prime conductors force divergence. Another consequence: f−δ cannot be an L² coboundary for the translation if P is infinite, since each prime contributes a positive amount bounded below to the squared norm of the prospective transfer function; equivalently such a coboundary would make all V(H) bounded.

## Quiet lengths coexist with divergence

Choose p_{j+1}>2^j M_j² with M_j=∏_{i≤j}p_i (and take p_{j+1}>M_j). At H=M_j the first j primes give a deterministic count for every Haar start. Each remaining prime can hit at most one of the H sites and does so with probability H/p, independently of the other primes. Total deletions from the deterministic count are bounded by the sum of these Bernoulli variables, so V(H)≤HΣ_{p>p_j}1/p+(HΣ_{p>p_j}1/p)². This tends to zero. Choosing the first prime large makes δ as close to one as desired. For the finite formula direct exact integer checks on modulus 2,15,30,105,210 match the result after wiping out denominators by M⁴.

## Three transfer tests

- [July S57's doubly balanced resonances](https://github.com/eliottcassidy2000/math/blob/1af620e90a1c0d088f8f9ca0b5f2366369421bd6/00-navigation/SESSION-LOG.md#mac-mini-2026-07-08-s57-cont6----rigorous-far_dev-is-supported-entirely-on-doubly-balanced-resonances--the-variance-farew2-and-varwnear-are-provably-one-wall-leading--3-aps-support-2-contributes-0-lem-007-hyp-5357) shows why first-moment darkness does not imply a mode is absent from the variance. Here CRT characters separate the modes exactly.
- [The D_m Parseval–Bernstein ledger](https://github.com/eliottcassidy2000/math/blob/45ed1ca5fd8324ebcdd4b3a31d69c9192aad8252/01-canon/theorems/THM-677-Dm-parseval-bernstein-sharpening.md) keeps the window kernel separate from the spectrum. Here its complete length average is explicitly a Jordan totient, not a uniform-in-length estimate.
- [October's exact Collatz ROOT octaves](https://github.com/eliottcassidy2000/math/blob/2054a8a273ec953d0c6b5f0a4dfe569e14ad7063/05-knowledge/results/collatz_root_current_exact_20261017.out) record energy and sign persistence separately; here high aggregate energy coexists with arbitrarily quiet named lengths, so pointwise scale claims must be tested independently.
