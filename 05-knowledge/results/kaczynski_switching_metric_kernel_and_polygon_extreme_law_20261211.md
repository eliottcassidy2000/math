# The moving twisted layers have a metric-kernel limit

The [two-excess classification](./kaczynski_switching_twisted_second_layer_two_branch_kernels_20261211.md) and [Euler's all-layer half-edge count](https://app.slack.com/archives/C0CR5PHT4LR/p1796961516392049) determine the multiplicity at each fixed moving excess. They also give a joint geometry law for a *uniform surviving Walsh support orbit*: its contracted kernel, metric lengths, admissible parities, and largest independent polygon have an explicit limit.

Fix r>=1 and take n+r even, j=n-1+r. Put t=t_n at the distinct-polygon saddle, t~pi/sqrt(48n), and let n tend to infinity. With probability tending to one the support has one isolate and r quartic branch vertices. Its limiting contracted metric kernel can be sampled as follows:

1. Pair the 4r labeled half-edges of r quartic vertices uniformly; forget the labels on the resulting multigraph.
2. Independently put a rate-one exponential length on each of its 2r edges. These are the limits of the original path or loop lengths multiplied by t.
3. Given the kernel, assign a uniform admissible vector of length residues modulo 4, independent of the exponential lengths. A loop needs residue 2 or 3; a component of four parallel paths needs odd sum of the four E values from the two-excess classification. No other parity restrictions remain in this limit.

The largest independent polygon L_max has the independent Gumbel limit

    P(t L_max - log(1/(4t)) <= x) -> exp(-exp(-x)).

In particular the total length of the branch-edge strings, on scale t, is Gamma(2r,1); their proportions are independent Dirichlet(1,...,1). A kernel edge has length of order sqrt(n), while the largest separate polygon is of order sqrt(n) log n. The statement is a fixed-r law, not uniform in the excess.

## Unconditioned metric and tail laws

Give every support of size j the common Boltzmann factor exp(-tj) before conditioning on exactly that size. Independent polygons are then independent Bernoulli choices, with probability (1+exp(t l))^(-1) for l=3 mod 4. A fixed kernel contributes a finite-dimensional sum over length residues. Full-dimensional terms have distinct lengths; coincidences and low-length exceptions have relative mass O(t). In each residue tube, after multiplication by t the lengths converge to independent Exp(1), by elementary product Riemann sums. The tubes with admissible mod-4 data all have the same leading density. The automorphism/equality test is exactly the one used in Euler's half-edge calculation: the residue restrictions for loops and four-parallel components cancel the subgroup fixing every edge of the kernel. Thus the asymptotic mass of a topology is proportional to 1/|Aut_half-edge|, exactly the topology law of uniform pairings. Lower-dimensional kernels and supports with no isolate have total relative weight O(t), or smaller.

For independent polygons, put L=(log(1/(4t))+x)/t. The sum of the selection probabilities for lengths greater than L converges to exp(-x), by the geometric tail over the 4-spaced lattice. Their squares sum to o(1), so the probability of no larger polygon converges to exp(-exp(-x)). The kernel and this event are independent before conditioning.

## Conditioning on the exact Walsh degree

Write S for the sum of the selected polygon lengths. Its mean is the saddle j, and its variance sigma^2 is asymptotic to (pi^2/24)t^(-3). The same lattice local limit (uniform central asymptotic 1/(sqrt(2pi) sigma), and a global O(1/sigma) bound) holds after dropping lengths greater than L. The cutoff removes only O(t^(-1) log(1/t)) mean and O(t^(-2) log^2(1/t)) variance, which are respectively o(sigma) and o(sigma^2). The local limit is also uniform under shifts of size O(1/t) from bounded scaled kernel lengths.

For completeness, the integral proof needs only the block of lengths l=4m+3 with l between 1/t and 2/t. On that block the Bernoulli parameters are bounded away from 0 and 1. The characteristic-function modulus is bounded by exp(-c sum sin^2(l theta/2)). For |theta|<=c_0 t the sum is at least c theta^2 t^(-3). Outside a Ct-neighborhood of the four quarter-turn frequencies the geometric-series formula gives a lower bound c/t if C is large enough. In the intervening annuli of width O(t), the Riemann-sum integral of sin^2 is uniformly positive except at theta=0 with zero scaled offset: a nonzero quarter-turn has residue 3 and thus a nonzero fixed phase. Inside the central Gaussian arc the third cumulant bound O(t^(-4)) is o(sigma^3) and gives the Gaussian approximation. The same block remains after dropping the largest lengths. Fourier inversion proves both local claims.

Now condition on a kernel with bounded scaled lengths. Its completion probability at size j is asymptotic to 1/(sqrt(2pi) sigma), independent of its individual lengths, residue tube and topology. If one also asks for no polygon exceeding L, the same calculation with the truncated product multiplies the completion probability by the Gumbel factor. The global O(1/sigma) majorant permits removal of the bounded-length restriction by exponential tightness. It also keeps the lower-dimensional kernel contributions negligible after conditioning. This proves the joint law for a uniform orbit at exact degree rather than only for the Boltzmann mixture.

The same proof applies with an extra marked statistic in any fixed number of edge-residue slots. Gaussian-sized polygon fluctuations absorb the entire O(1/t) kernel shift, so no spurious whole-layer congruence constraint appears on the metric kernel.

Archive cross-checks: the [loop-five half-edge engine](https://github.com/eliottcassidy2000/math/commit/5230f1266aa4363c5169c044c43960459cc98a40) suggested carrying the labeled configuration law instead of only its total count; the [Watson tail bridge](https://github.com/eliottcassidy2000/math/commit/d65eda8cfe94fa39af17a327e71855d8dcc1e875) suggested testing a separate extreme-value scale under the same tilt; the [early unified Burnside enumerator](https://github.com/eliottcassidy2000/math/commit/24654d464722c9ef90215d8e1752fa3ba61e8395) suggested passing to orbit weights only after retaining all local decorations.
