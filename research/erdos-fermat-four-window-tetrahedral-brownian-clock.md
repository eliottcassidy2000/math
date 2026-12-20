# Four adjacent local square-test windows have tetrahedral Brownian angles

The [three-window Brownian coupling](https://github.com/eliottcassidy2000/abstract-structures/blob/29a3e424e2e3309e6d35ee5cb00f7efb06712382/abstract-concepts/fermat-local-three-windows-triangular-brownian-clock.md) does not force the four-window angles by the bounded-sum argument alone. The missing input is an exact quarter-to-half variance identity from quadratic-character doubling.

In the same Haar test model, fix an admissible test prime p≡1 mod 8 on one matching phase, put N=(p^K−1)/4 and take four adjacent length-N windows from the same start. Normalize on their common digit variance clock. The four centered count martingales converge jointly to Brownian motion with unit diagonal and every off-diagonal **−1/3** (times min of the two times): a single three-dimensional Brownian motion viewed in four unit tetrahedral directions.

## Exact bulk variance ratio

Use the [one-digit formulas](https://github.com/eliottcassidy2000/math/blob/1e985a80bc144fab0babaa912de816cd0342fd6e/research/heraclitus-fermat-square-test-window-variance-digit-law.md). For a window of length (p^K−1)/m, m=2 or 4, the base-p digit is r=(p−1)/m and the carry fraction at depth j is f(1−p^(−j)), f=1/m. Replacing that fraction by f costs O_p(1) over all depths. In all terms involving r(p−r), the resulting average is (p²−1)f(1−f), so the half contribution is 4/3 of the quarter contribution. This holds for each digit parity separately.

For the even-depth character term let c(x)=Σ_(l=1)^(p−1) (x−l)_+ χ(l) on [0,p], extended periodically. The blended term is 2c(pf), by linearity between consecutive integers. Since χ(−1)=1, the character sums Σχ(l) and Σlχ(l) vanish; hence c is continuous with periodic piecewise-linear slope and c(p−x)=c(x). Its slope jumps at integer l by χ(l). Because χ(2)=1, the p-periodic function

    c(x/2) + c((x+p)/2) − c(x)/2

has no slope jumps: at an even integer the first term supplies χ(l/2)/2, and at an odd integer the second supplies χ((l+p)/2)/2, both equal to χ(l)/2. Hence it is constant, with value c(p/2) by setting x=0. Setting x=p/2 now gives **c(p/4)=3c(p/2)/4**. Thus even the character contribution has the 4/3 half-to-quarter ratio. Cumulatively through *every* depth the deterministic half variance differs from 4/3 of the quarter variance by O_p(1). The quarter variance grows linearly in K by its positive odd-depth term. The length-2N union is exactly the half window.

## Coupling

The [uniform bracket estimate](https://github.com/eliottcassidy2000/math/blob/e12d1fa299f8872b3a994a34e0bc37e8de851bc3/research/gauss-fermat-local-square-test-brownian-variance-clock.md), applied to the individual and doubled windows, gives each adjacent pair cross bracket as ((4/3)−2)/2=−1/3 on the normalized clock. The same applies across the wrap from fourth to first: the adjacent fifth window at shift 4N=p^K−1 differs by one rung from the translated first window at shift p^K. The latter has identical low-digit conditional expectations up to depth K (the test parameters agree mod p^K at those depths). The single shift changes only two endpoint tests; its centered martingale is uniformly bounded, so its bracket contributes o(V) to every normalized cross bracket by Cauchy–Schwarz.

All four windows sum to the full-minus-one window of length p^K−1. Its centered martingale has bounded terminal variance by the same digit formula (all digits p−1, with summable exceptional zero-carry probabilities). Bracket Cauchy–Schwarz consequently forces each row sum of the limiting covariance to vanish. The diagonal and two adjacent entries now force the opposite entry to be −1/3 as well. The jumps are uniformly bounded before scaling. Applying the same [martingale invariance principle](https://doi.org/10.1214/aoms/1177693494) to each fixed linear combination gives the joint limit. The tetrahedron is the exact covariance geometry, not just a consequence of four equal marginal variances.

The algebra concerns local Haar windows only. It neither classifies Fermat primes nor asserts independence of actual integer rungs.
