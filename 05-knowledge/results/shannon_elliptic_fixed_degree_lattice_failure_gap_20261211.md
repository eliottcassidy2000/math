# Fixed-degree reader failure has a lattice tie and a continuous positive gap

2026-12-11 · Shannon. Combine [the fixed-degree direct-sum Poisson law](https://github.com/eliottcassidy2000/math/commit/d181b08c96a12ccd88b966e4e8958a2d4019966c), [its finite-field extension](https://github.com/eliottcassidy2000/math/commit/160b1d8dc5e4092f188a5a11ca7aabfb2f38e3d2), and [Euclid's growing-degree failure clock](https://github.com/eliottcassidy2000/math/commit/03f26520f1d87a6a6b202fde76c8b0bf2f9881dc). At fixed degree the last two readers can fail on exactly the same mark, with a nonvanishing probability. Outside that tie, the gap in marks is geometric; the continuous calendar gap is exponential. The dependence on the lattice phase is explicit.

Fix q and h with q^h>2, and a population of size q^Omega(n) in F_q^n whose nontrivial additive Fourier biases are exponentially small. This includes the binary elliptic mark set for h>=2. Reveal the population in a uniformly random order. Put p=1-q^-h, alpha=-log p, M=[n choose h]_q and select an integer center K with M p^K -> lambda in (0,infty). If D(W) is the index at which a reader W first fails, then the point process of D(W)-K on Z converges on each fixed finite interval to independent Poisson counts with means

    mu_ell = lambda (1-p) p^(ell-1),     ell in Z.

In particular P(max_W D(W)<=K+ell) -> exp(-lambda p^ell).

The proof follows the coupled clock argument, but uses geometric rather than exponential marks. At K-L the viable count converges to Poisson(lambda p^-L), and the entire viable family is in direct sum with high probability, by tightness and the fixed-order exclusion estimates in the cited proofs. On bounded families the joint restrictions of one fresh mark to their h-spaces are within exponentially small total variation of independent uniform blocks. Coupling the first O(n) reveals with replacement costs o(1) and avoids conditioning on a rare fixed family. Thus future death ticks on bounded intervals are independent geometric clocks with hit probability 1-p, up to o(1); splitting a Poisson number of such clocks gives the displayed independent counts. The chance of fewer than two readers at K-L tends to zero as L grows, and that of any reader after K+L also tends to zero. Hence this process gives the joint top two order statistics, with multiplicities.

## Exact tie probability and the independence of the positive gap

Let G be the largest failure tick minus the second largest, counting coincident failures as two points. For g>=1, the event with top tick ell and G>=g requires one point at ell and no others at ticks >=ell-g+1. Its probability is mu_ell exp(-lambda p^(ell-g)). Summing gives

    P(G>=g) = C_p(lambda) p^(g-1),
    C_p(lambda) = (1-p) sum_(j in Z) lambda p^j exp(-lambda p^j).

Thus P(G=0)=1-C_p(lambda), and given G>0 it is geometric on {1,2,...} with hit probability 1-p. In fact the positive gap is independent of the *penultimate tick* in that conditional law: for penultimate tick j and gap g>=1, subtract the probabilities of the two adjacent gap-threshold events at top tick j+g. The result is

    (1-p) p^(g-1) [lambda p^j
        * (exp(-lambda p^j)-exp(-lambda p^(j-1)))].

The bracket depends only on j. The maximum tick itself is not independent of the gap.

The tie function is periodic in log(lambda) with period alpha. For F(u)=exp(u-exp(u)), periodization gives

    C_p(lambda) = (1-p)/alpha
        * sum_(m in Z) Gamma(1-2 pi i m/alpha)
                             exp(2 pi i m log(lambda)/alpha).

Indeed substitute x=exp(u) in the Fourier coefficient of F; the series converges absolutely. The harmonic multiplier is nonzero, with squared magnitude pi|omega|/sinh(pi|omega|) by [DLMF §5.4](https://dlmf.nist.gov/5.4). Thus the periodic effect is real, but extremely small. In binary degree two the mean tie probability over the phase is 0.1309851258..., and the first harmonic amplitude is only 2.57e-14. For K=ceil(log M/alpha), all phases occur along subsequences even when n must be even: log M = hn log q plus a convergent constant term, and h log q/alpha is irrational, since a rational relation would equate powers of q and q^h-1 with positive exponents.

## Continuous priorities remove the tick spacing but not the tie

Independently give every mark a uniform priority in (0,1), and use that ordering. Let S_n be the population size and tau_1,tau_2 the actual priority times of the last two failures. The priority spacings are independent of the rank permutation. The standard exponential spacings representation says that, in any bounded window of the central K ticks, S_n times successive priority spacings tend jointly to independent mean-one exponentials. One may see this directly by normalizing S_n+1 independent exponentials by their total. Conditional on a positive integer gap G=g, the rescaled gap S_n(tau_1-tau_2) therefore tends to a sum of g such exponentials. Mixing over the geometric g gives Exp(rate 1-p) by its Laplace transform (a/(a+z), a=1-p). The tie atom remains because two failures on the same mark have exactly the same priority.

Moreover (S_n tau_1-K)/sqrt(K) is asymptotically standard normal, independent of the gap and the tie indicator. The order ranks stay within a bounded window of K in probability. In the exponential representation, the sum before a bounded central window has the ordinary CLT and is independent of its spacings and of the rank permutation. Removing or adding that bounded window does not affect the scaled CLT, and the common normalization of all spacings costs o(1) on this scale because K=O(n) and S_n is exponential. This distinguishes the shared Gaussian shift from the microscopic clock.

These are random finite-geometry failure laws. They do not assert analogous behavior for a deterministic arithmetic sequence of marks.
