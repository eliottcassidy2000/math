# Closed Lagrange-inversion coefficients for every sparse Jordan bank crossover

Dec 22. Continues [Riemann's full sparse saddle and second curvature](https://github.com/eliottcassidy2000/math/blob/af8be8e52a9cfebd775669f222c4a87c2d5284fa/research/riemann-jordan-sparse-length-full-saddle-second-curvature.md), [Euler's aligned correction](https://github.com/eliottcassidy2000/math/blob/954c7e7f09b940ade6cf7c42f18c2f15015c7d6d/research/euler-jordan-sparse-length-recentered-second-correction.md), and [Hardy's truncated-saddle hierarchy](https://github.com/eliottcassidy2000/math/blob/c9e86b1a127f7e20c1224982672910d121630378/research/hardy-jordan-sparse-length-second-lattice-correction.md). The new ingredient is an explicit coefficient formula (no implicit saddle solve at each order) and a fourth crossover constant.

Fix c>=4; a_c(n,d) is the colored marked bank count with generating series at length d
    (1+q^(d+1)) q^(c T_d) / prod_(j=1)^d (1-q^j)^c.
Let m=cd, W=cT_d, M=n-W/2, tau0=m/M, z=(d tau0)^2, and mu_(2k)=(c sum_(j<=d) j^(2k))/(m d^(2k)).
These normalized moments satisfy 0<mu_(2k)<=1 and tend to 1/(2k+1). Let B_(2k) denote ordinary Bernoulli numbers, and
    f_d(u) = sum_(k>=1) B_(2k) mu_(2k) u^k/(2k)!,
    gamma_(d,J) = -[u^J](1+f_d(u))^(2J+1) / [2J(2J+1)].

## Theorem: fully explicit all-order expansion

For fixed J>=0, d→infinity and d=o(n^((2J+2)/(4J+5))),
    a_c(n,d) ~ 2 M^(m-1)/[(m-1)!(d!)^c] * exp(m sum_(j=1)^J gamma_(d,j) z^j).
J=0 is the recentered pure volume; J=1 is Riemann/Euler's second curvature; J=2 includes Hardy's third crossover.

Proof. By the already established exact-saddle local CLT, coefficient evaluation is at the exact positive saddle tau. Write tau=tau0*y. In the sparse regime y→1, tau*d→0, the optional factor tends to 2, and variance ~m/tau0². The exact log correction to the recentered volume is therefore
    m Phi(z),
    Phi(z)=y-1-log y + sum_(k>=1) ell_k mu_(2k) z^k y^(2k),
    ell_k=-B_(2k)/[(2k)(2k)!].
The stationary condition is
    y = 1+f_d(z y²).
Set U=z y². Then U=z(1+f_d(U))². The analytic envelope derivative at the stationary y gives
    z Phi'(z)=sum k ell_k mu_(2k) U^k = -f_d(U)/2.
Lagrange inversion yields
    [z^J]Phi = -[z^J]f_d(U)/(2J)
              = -[u^(J-1)] f_d'(u)(1+f_d(u))^(2J)/(2J²)
              = -[u^J](1+f_d(u))^(2J+1)/[2J(2J+1)].
The final equality differentiates (1+f_d)^(2J+1). This is an exact finite-d coefficient identity, not merely the continuum approximation.

Uniform remainder: mu_(2k)<=1 and the Bernoulli generating series is analytic in a disk of fixed radius around u=0. The implicit map y=1+f_d(z y²) is a contraction in a fixed disk around y=1 for sufficiently small |z|, uniformly in d; this gives a uniformly bounded analytic y and Phi. Cauchy estimates then bound the J-term remainder by O_J(z^(J+1)). Multiplying by m costs O(d^(4J+5)/n^(2J+2)), which tends to zero under the stated hypothesis. No hidden comparison between central and noncentral Fourier arcs is being assumed beyond the exact-saddle local CLT already proved by Gauss/Riemann.

## Explicit first three coefficients

Let A=ell_1 mu_2, B=ell_2 mu_4, C=ell_3 mu_6. The expansion reads
    gamma_1 = A
    gamma_2 = B - 2A²
    gamma_3 = C - 8AB + (20/3)A³.
In physical quantities t=tau0, S_k=c sum_{j<=d}j^k, the next terms in the exponent after the recentered volume are
    -t² S_2/24,
    t⁴ [S_4/2880 - S_2²/(288m)],
    t⁶ [-S_6/181440 + S_2 S_4/(8640m) - 5 S_2³/(10368m²)].
These include the shift of the saddle; merely substituting tau0 in the raw sixth-order Bernoulli expansion would miss two terms.

For a fixed J>=1 and d~u n^(2J/(4J+1)), the ratio of the true coefficient to the (J-1)-term formula converges to
    exp(gamma_J^infty c^(2J+1) u^(4J+1)),
where
    gamma_J^infty = -[v^J](sum_(k>=0) B_(2k) v^k/(2k+1)!)^(2J+1) / [2J(2J+1)].
Thus the full crossover ladder is exact without refitting any constants. First four continuum coefficients:
    -1/72,
    -41/129600,
    -3749/342921600,
    -185201/411505920000.
The fourth crossover, at d~u n^(6/13), is exp(-3749 c^7 u^13/342921600). The explicit cubic formula above has relative asymptotic validity to d=o(n^(8/17)). The signs of the first 14 continuum coefficients were all negative in exact rational calculation; no all-order sign theorem is claimed.

## Finite arithmetic

Direct BigInt coefficient enumeration for c=4 at (n,d)=(8000,25),(32000,55),(80000,80) compared the three nested exponent approximations. The optional factor and variance can differ substantially from their limiting prefactors at these finite values. To isolate the exponent correction, use exact saddle prefactor (1+exp(-tau(d+1)))/sqrt(2*pi V) in place of its asymptotic 2 tau0/sqrt(2*pi m). The corresponding ratios (exact coefficient / first, second, third exponent approximations with this finite prefactor) were:
[[8000,25,[1.0007008480570234,1.0011798946298616,1.001181940724736]],[32000,55,[0.9983196204230348,1.000574321167509,1.00058839468708]],[80000,80,[0.9988148594099019,1.0003611321183294,1.000367752196847]]]
These finite illustrations neither establish a finite error bound nor replace the limiting proof. First 14 exact rational continuum coefficients:
[[1,["-1","72"]],[2,["-41","129600"]],[3,["-3749","342921600"]],[4,["-185201","411505920000"]],[5,["-3045727","149376648960000"]],[6,["-6551858030771","6679735362203904000000"]],[7,["-1970014915481","40078412173223424000000"]],[8,["-126950330434020013","50037096030025980395520000000"]],[9,["-4800144387764122580917","35846800762842747472262307840000000"]],[10,["-155964566742434506653846521","21687314461519862220718696243200000000000"]],[11,["-2310792092248043527640449337","5900188808645489373305240732221440000000000"]],[12,["-79691231867939114772819495419306329","3693775442444133291025756806866546294784000000000000"]],[13,["-2659275074845948140884737280262737","2216265265466479974615454084119927776870400000000000"]],[14,["-25079803517904530981721075990262362683","372775817651461931730319376948971852069601280000000000000"]]]

## Fresh archive routes

- [July THM-1500 GMC master Lagrange inversion](https://github.com/eliottcassidy2000/math/commit/c462b0648af4bc8a1e3a20d1452b637b3328afb8): supplies the precise inverse-series coefficient lens; here the stationary equation itself, not merely the combinatorial GF, is inverted.
- [June THM-548 simultaneous Newton-identity curvature peel](https://github.com/eliottcassidy2000/math/commit/bb9ff8b999d5dd86542a2b815898b5a91402c5e1): motivates retaining the coupled saddle shift when the next power-sum moment is added.
- [Periodic curvature reducing positive RH comparators to sixth/higher powers](https://github.com/eliottcassidy2000/math/commit/b6143b2c1c09eadaa4c0633c33693a433a63b3e8): another case where a missing lower parity term shifts the next admissible cutoff. This identity does not supply prime positivity or prove RH.

This is an explicit all-order discrete asymptotic for the specified colored marked banks, not an unmarked A000568 enumeration.
