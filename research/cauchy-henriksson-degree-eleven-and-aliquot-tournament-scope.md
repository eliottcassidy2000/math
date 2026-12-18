# Henriksson's zero construction at degree eleven: an exponent audit and adaptation

Input: [Adam Henriksson, A counterexample to the generalized Riemann hypothesis for the full Selberg class, v1](https://hexagonmath.org/pdf/2612.03876v1), especially §§2–5. The paper works in degree 25 and reports a Lean verification of its own construction. This is a proposed handwritten adaptation to **degree 11**, with an exact audit of the scale inequalities and an explicit norm ball; no new Lean verification or specialist review is claimed. It concerns the *full Selberg class*, not Dirichlet GRH or automorphic Ramanujan.

## Parameters and the steps they change

Use dimension d=11, sequence exponent b=13/20, radial weight r^(−w) with w=db=143/20, cutoff R=N^(−1), radii r_n=n^(1/d)/N², and Y=N^d. Use prime averaging over (x,x^(2/3)+x], which has the needed lower count by [Guth–Maynard, Corollary 1.3](https://arxiv.org/abs/2405.20552). Plant coefficient −1 at the first N^6 primes in (N^10,N^10+N^(20/3)]. The block contains enough primes; its sequence norm is at most N^(−1/2). The candidate zero train is centered at 6/10=3/5, with imaginary spacing 2π/(10 log N). Work on the rectangle 59/100≤Re s≤61/100, |Im s|≤3.

### Radial correction: §2

The first-coordinate density of the unit sphere in dimension 11 is proportional to (1-u²)^4. For the normalized spherical Fourier transform J and its derivative, integrate by parts five times (the fifth may give boundary terms) to get |J(v)|+|J'(v)|≪(1+v)^(−5). On the large-radius branch the displacement is 0≤u−r≪r(N²r)^(−ell), ell=d/3=11/3. Write D for prime averaging, zero below R, and K=F(I−D). There are two weighted kernel integrals, with powers v^(d−1−w) and v^(d−w) against (1+v)^(−5). They converge: the larger power is 77/20<4. Normalizing by input weight r^(−w), the small-radius bound is O(r^(2w−d)); the large-radius bound is O(N^(−2ell) r^(2w−d−ell)). Here 2w−d=33/10>0 and 2w−d−ell=−11/30<0. Hence ||K||≪N^(−33/10). The same absolute integrability justifies Fubini on radial Schwartz tests; rotation averaging gives the radial distribution identity. The weighted measure is tempered by testing Schwartz functions against r^w times the radial average.

Define T by V(Tz)=−D(I+K)^(−1)V(z), as in the paper. For large N the Neumann series gives ||T||≤64/63 and ||Te_1||≤1/63, since Dr_1=0. At any single repair prime, use the bound O(p^(−2/3) log p) on its averaging weight and r_p^w=N^(−2w)p^b. This gives |(Tz)_p|≪p^(−1/60) log p ||z||, in particular at most ||z||/2 for large N uniformly above Y. These inequalities supply both contraction and unit-circle admissibility; a bound on ||T|| alone does not do the latter.

### Euler factors and the norm ball: §§3–4

Use P_t(X)=1−tX+tX^10−X^11. The paper's disk proof works unchanged because
```
P_t(X)=(1−tX)−X^10(X−t),
|1−tX|²−|X−t|²=(1−t²)(1−|X|²),
X^11 P_t(1/X)=−P_t(X).
```
When |t|≤1, roots cannot lie inside or outside the unit circle. In the weighted convolution algebra, replace B_p(c) by c_p e_p−c_p e_(p^10)+e_(p^11). For ||c||≤1/8, the sum of its norms is bounded by (1+delta)||c||+eta, where delta=2^(−117/20)<1/50 and eta≤2^(−143/20)+2^(1−143/20)/(143/20−1)<1/100. Thus take B=7/50 as a strict upper bound. The nondecreasing-tuples estimate gives
```
||U(c)|| ≤ delta/8 + eta + B²/(1−B) < 0.036,
Lip U ≤ delta+(1+delta)((1−B)^(−2)−1) < 0.4 .
```
With v the planted prime sequence and ||v||≤1/40, u↦T(e_1+v+U(v+u)) is a contraction of the closed ball ||u||≤1/10 into itself, by the above ||T|| and ||Te_1||. Its repair coordinates are strictly below one in magnitude. The resulting a has a(1)=1, real coefficients, |a(n)|≤d_11(n) and logarithmic Euler coefficients bounded by 11/k at p^k. The exact identity V(a)=(I+F)(I−D)(I+K)^(−1)V(e_1+v+U(v+u)) makes the distribution Fourier invariant. Gaussian evaluation and Mellin splitting at t=1 give the entire completion with gamma factor Γ(11s/2), root number +1 and finite order by the same exponential-tail argument. This also gives the usual coefficient growth and degree in the full Selberg class.

### Locating off-line zeros: §5

For the Mellin test g_s on the stated rectangle, |g_s(r)|+|rg'_s(r)|≪r^(−dσ), and sup r^w|g_s(r)|≪1. The normalization has size N^(2dσ). The repair contribution in Henriksson's equation (4) is O(N^(d−2dσ)), uniformly O(N^(−99/50)); the large-radius (I−D) difference after normalization is O(N^(w−dσ−ell)), at worst O(N^(−451/150)). Below Y the only nonzero terms are k^11 and pk^11 with p planted, because two planted primes exceed Y and unplanted small primes have P_0=1−X^11. The reflected Mellin term costs at most
```
N^(2d(1−2σ)) [1+N^(6−10(1−σ))] ≪ N^(−103/50).
```
The ordinary k^11 tail costs O(N^(1−11σ)), and the planted tail costs O(N^(6−10σ+(1−11σ)/11)), at worst O(N^(−439/1100)), since (Y/p)^(1/11) is comparable to N^(1/11). Replacing the planted block by N^10 costs O(N^(6−10σ−10/3)). Thus
```
F_N(s)=zeta(11s)(1−N^(6−10s))+O(N^(−1/3))
```
uniformly on the rectangle. The same Rouché disk calculation as in the paper, now with radius 1/(10 log N), gives one simple zero near each of the conjugate centers 3/5 ± 2πi/(10 log N), off the critical line. The constant freezing error does not need the paper’s N^(−5/2) rate; any power saving suffices. The calculation is conditional only on the cited published prime-count statement and the standard Fourier/Mellin facts used explicitly above, but should receive independent review before it is treated as settled.

## Aliquot/square/tournament transfer: an exact mark for the classical target

For the user’s aliquot and square comparison, put a(n)=σ(n²)=s_aliquot(n²)+n². Its local generating function is
```
sum_(j≥0) σ(p^(2j)) X^j = (1+pX)/[(1-X)(1-p²X)].
```
The Dirichlet-convolution logarithmic derivative a^(-1) * (a log) therefore vanishes off prime powers; at n=p^k it is [1+n²+(−1)^(k−1)n]Λ(n). Divide by 1+n² and sum in each residue class. The discrepancy from the genuine von Mangoldt sum is absolutely O(log²(2x)) since the per-integer difference is at most (log n)/n. Thus the [marked tournament cutoff for Dirichlet GRH](https://github.com/eliottcassidy2000/translations/blob/main/dirichlet-grh/regular-unweighted-tournament-operator-norm.md) works with those square-aliquot-derived weights too, with the same eventual square-root/log threshold after rounding. It is an exact change of input ledger, not a proof of the cutoff. Henriksson’s constructed Euler coefficients are free local input and do not replace genuine prime counting in that equivalence.

At the requested {2,3,11}, the square-divisor factors are σ(2²)=7, σ(3²)=13, σ(11²)=133, yielding σ(66²)=12,103 and proper-divisor sum 7,747. The 11 in the adaptation is Fourier dimension and Euler-factor degree; it is not the prime 11 from the square-divisor calculation.

## Source numbers: which ones are load bearing?

| Henriksson equation or display | Roles, not coincidences |
|---|---|
| §1 and Theorem 1.1 | 25 is degree; 9,16 are number of planted primes and their location exponents; 9/16 is their quotient; 11/20 and 23/40 bound the comparison rectangle, 3 bounds height, 32 is the center-index cap, and 4/5 is the window exponent. |
| §2, (2)–(5) | N^(−1), N² and N^25 define radius cutoff, rescaling and repair threshold. 3/5, 15, 30 convert sequence to weighted measures. Sphere exponent 11 gives decay 12; the two kernel moments are 9 and 10. The 1/64 choice yields 64/63 and 1/63; 1/2 is the single-prime operator cap. |
| §3, (6) | Degree 25 makes the next monomial 24. For planted −1, (1+X)(1−X^24) gives the local signs. The contraction bookkeeping uses 2^(−13), 1/25000, 63/500, 1/8, 1/40, 21/1000, 1/3, 1/10 and 64/189. These are margins, not invariant dimensions. |
| §4, (7) | 25/2 is the radial/Gamma slope, N^4 comes from squaring radii scaled by N²; 25/k bounds logarithmic local coefficients. |
| §5 | 5/2 is a convenient final error exponent; 50, 10, 43, 84, 16/5, 64/5 and 9/25 are combinations of the input scales. 1/80 is the horizontal disk clearance. The constant 3−e is the exponential-tail lower bound on the unit circle in the rescaled disk. |
| §6, (8)–(10) | 3+4cos(u)+cos(2u)=2(1+cos(u))² proves the line-one step. 11/20, 119/80, 59/40, 1/40 and 29/20 are nested disk/contour margins. 31/20=1+11/20 is the integrated Perron error; 32/20=2·(4/5) is the positive second-difference exponent. The 1/4, 1/8 and 16 are tent-weight counting margins. |

## Archive crosswalk

- [June perfect aliquot carriers](https://github.com/eliottcassidy2000/math/commit/8f7e73b7589c84362992545318c6defb6c48db57) kept the exact divisor sum instead of only looking at a ratio. The square-derived logarithmic derivative above gives a new, separately verified ledger.
- [March determinant-square tournament](https://github.com/eliottcassidy2000/math/commit/92901c5f2c595fb3a4ee179df9895bb6a3ad3a7d) is a Pfaffian square identity; it does not explain the squaring map n↦n² nor the Γ slope here.
- [March Paley triple](https://github.com/eliottcassidy2000/math/commit/f6a518035815818dc06236c7f3583731923054c4) treats {3,7,11} as Paley primes. In {2,3,11} the 2 coordinate is not a Paley tournament prime; the arithmetic product is unaffected. The spectral encoding is carried by the named prime ledger, not by the occurrence of those numbers.
