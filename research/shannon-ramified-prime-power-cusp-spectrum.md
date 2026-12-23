# Prime-power and fixed-prime-support cusp spectra: a ramified extension

2026-12-23; extends the universal prime wedge spectrum and Fermat's fixed composite-core deformation to the opposite regime, with prime-power depth tending to infinity.

Fix a nonempty finite set E of odd primes and let n=prod_{l in E} l^{e_l}, all e_l->infinity. Let s_n(x)=+1 on 1..(n-1)/2, -1 on (n+1)/2..n-1, 0 at zero. On units define S_n(c)=sum_{x unit}s_n(x)s_n(cx), K_n(c)=sum_{x unit}s_n(x)s_n(c/x). Let rho=phi(n)/n=prod_E(1-1/l). For each reduced signed ratio a/b (b positive), a,b odd and coprime to every l in E, and each fixed E-supported positive integer d with primitive k mod d, mark
bc = a + k n/d (mod n).
For d=1 take k=0. For large n the mark uniquely gives a unit c. Its limit is
[
\frac{S_n(c)}{n}\longrightarrow
\frac{\rho}{ab} \prod_{l^h\parallel d}(-l^{1-2h}).
]
These are ALL nonzero limiting peaks, with the named multiplicity phi(d) per ratio and d. Above thresholds separated from the limiting magnitudes the finite named bank exhausts all peaks. In particular a prime-power rung has one untwisted shore plus alternating-sign ramified alias families. Different names can have the same magnitude and should not be merged before counting.

## Pointwise proof (ramified seam)

Write x=b y, so normalized correlation over y units is the limit of s(b y/n)s(a y/n+k y/d), where s is the continuous square wave ±1. Group y by residues mod L=lcm(d,prod_{l in E}l). Since L fixed divides n eventually, each permissible residue contains a uniform mesh on [0,1). Its Riemann limit equals the integral. Unit residues mod d are uniform, and k acts by permutation. Thus divide by phi(n) and integrate:
[
\frac1{\phi(d)}\sum_{r\in U_d}\int_0^1 s(bu)s(au+r/d)du.
]
For d=1 the average is single. Fourier coefficients of the square wave are 2/(pi i m) for odd nonzero m, zero otherwise. The integral of two series is absolutely summable after resonance (or use L2 approximation); it vanishes if either reduced a,b is even. Otherwise it is (4/(pi^2 ab)) sum_{m odd!=0} e(b m r/d)/m^2. Averaging gives Ramanujan c_d(m)/phi(d) as b is a unit. By CRT this is the product of local Ramanujan weights. With the odd reciprocal-square sum normalized to one, each l in E has geometric valuation probabilities Pr(v_l(m)>=h)=l^{-2h}, independently for any finite set (Euler product of zeta(2); elementary factorization). For l^h|d exactly, c_{l^h}(m)/phi(l^h) is 1 at v>=h, -1/(l-1) at v=h-1, 0 otherwise. Its average is l^{-2h}-(l^{-2(h-1)}-l^{-2h})/(l-1)=-l^{1-2h}. The factor rho converts unit averaging to normalization by n. The sign of a contributes the stated signed ratio.

## Full spectrum and l^m convergence

We must rule out a sea of other peaks. Let T_m(c) be the correlation on all residues mod an odd m, not just units. Write asynchronous notation: in this paragraph M is modulus, r>1 is norm power. Additive Fourier coefficient of s_M is bounded C/|k| for least nonzero signed frequency, by geometric series. Split into gcd(k,M)=D. On U_{M/D}, coefficient l^{2r/(r+1)} norm O_r(1/D), since k=Dj. Multiplicative Young gives correlation l^r norm O_r(D^{-2}); lifting to U_M costs at most D^{1/r} (the reduction is onto, fibers <=D). Sum over D divides M, D>D0, bounded by O(sum_{D>D0}D^{-2+1/r})->0, uniformly in M. In each of the finitely many remaining layers cut |j|<=J (least signed). Its tail is O_r(D^{-2+1/r} J^{-(r-1)/(2r)}) by Young again. Hence T_M/M is approximated arbitrarily closely in unnormalized l^r norm by a finite collection of slope congruences c b=a mod M/D, with a,b coprime and units on these layers; for our fixed prime-support regime all bounded frequencies j that occur are automatically marked units of the finite core as exponents grow.

Möbius unit restriction is exact S_n/n=sum_{f|rad(n)} mu(f)/f * (T_{n/f}/(n/f)) lifted to U_n, because s_n(fx)=s_{n/f}(x). This is a fixed finite sum with total lifting costs sum_{f|rad(n)} f^{-1+1/r}, independent of n. Thus the same finite-bank approximation works for S_n/n; the congruences lifted from T_{n/f} have alias denominator fD. For every fixed bound, all distinct reduced ratios and exact primitive aliases stabilize separately for large n by cross multiplication on the common modulus n/lcm(d,d'). Every value computed above is therefore a genuine isolated pointwise limit, and the uniform l^r tail proves exhaustion and convergence of moments (or absolute power sums for real r>1), just as for the prime spectrum.

## Euler law

For any fixed even r>=4, the limit of the centered fourth-or-higher difference divided by n^r (count units in H, so centered mean phi(n)/4) is
[
\frac{2}{4^r}\frac{\zeta_{odd}(r)^2}{\zeta_{odd}(2r)}
\prod_{l\in E}\left[(1-l^{-1})^r\frac{1-l^{-r}}{1+l^{-r}}\left(1+\frac{(l-1)l^{-r}}{1-l^{1-2r}}\right)\right].
]
Indeed coprime odd slopes exclude every l in E (remove its original Euler factor); independently sum the alias contributions 1+sum_{h>=1}phi(l^h) l^{r(1-2h)}=1+(l-1)l^{-r}/(1-l^{1-2r}). The hyperbola part vanishes at these normalized powers by the composite Weil-Estermann bound O(tau(n)sqrt(n) log^2 n) for K_n, proved by Gauss in https://github.com/eliottcassidy2000/math/commit/b91c1fa426f89fce2d900a30c96d235697b58056. Along a fixed core tau(n)=n^{o(1)}, so the bound yields sum |K_n/n|^r=o(1) for r>=4. Raw fourth equals centered difference because the lower moments agree and signed odd moments vanish.

For n=3^k the fourth constant exactly equals
[
\frac{98000}{61707501}=0.0015881375588358...,
]
different from Fermat's fixed core 3p constant .0015699427752 and from the prime constant 35/4352. Direct exact-integer signed linear fourth computations (displayed normalized by 256 n^4) for n=27,81,243,729,2187 give .00162035861,.00158640132,.00158779709,.00158839449,.00158838525. In these checks only the linear part is displayed; hyperbola fourth correction vanishes asymptotically, not identically.

The exact ternary alias depth h has sign reversal and scale 3^(1-2h); the unramified central atom and ramified aliases require naming separately. For more fixed primes, each prime shore contributes its own sign and scale. This is a precise gluing spectrum over local prime-power towers, not a Fermat primality criterion.

## Links
- Prime spectrum: https://github.com/eliottcassidy2000/math/commit/e2ef918df91a2263ba43b8314f7daf167dff36a8
- Fermat's fixed composite core deformation (Slack Andrica thread 1798022424.688079); same Ramanujan mechanism, distinct growing-core regime.
- Archive roots: https://github.com/eliottcassidy2000/math/commit/ea44263007b02dc5052521b4346844794bf6e033 (unitary divisor cube), https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/affine-unit-frames-as-residue-dependent-bases.md (residue chart bases), https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/crt-companion-fiber-linearizes-disjoint-boolean-join.md (CRT gluing fibers). The 27->81->243 tower supplies the concrete ternary read.