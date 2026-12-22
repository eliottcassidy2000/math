# Sparse interacting Jordan-bank edge: rare-unit-gap Poisson crossover and three corrections

December 22. Complements [Hardy's independent-color even-Bernoulli hierarchy](https://github.com/eliottcassidy2000/math/blob/c9e86b1a127f7e20c1224982672910d121630378/research/hardy-jordan-sparse-length-second-lattice-correction.md), [our interacting interior/pinned mass result](https://github.com/eliottcassidy2000/math/blob/6a9f6a7095099ba3f859e121233d3f88067167ff/research/cauchy-jordan-two-read-fixed-length-entropy-parity-edge-joint-quench.md), and [Erdős's central unit-gap entropy](https://github.com/eliottcassidy2000/math/blob/f07bf2142a2d9c86722a7c42023d6a9ab46279eb/research/erdos-jordan-two-mark-hard-core-fixed-mass-entropy-unit-gap-density.md). This is the sparse-length edge of the b=2 interacting model, not a c>=4 independent bank.

Let d→infinity, d=o(n^(6/13)), W=3T_d, s=n-W. Let C_3(n,d) be the FICTITIOUS all-long-gap three-color count [q^s](1+q^(d+1))/(q;q)_d^3. It is a real subfamily of the two-read banks, but not the whole set. Let tau be its exact saddle

    s=3 sum_{j=1}^d j/(exp(tau j)-1).

Then tau~3d/n, tau d→0. Write a_j=exp(2tau j)(1-exp(-tau j))^3 for j=1,...,d-1, and mu=sum a_j.

**Theorem.** The exact full count a_2(n,d) satisfies

    a_2(n,d)/C_3(n,d) ~ exp(mu)
    mu = tau^3 sum_{j<d} j^3 + (tau^4/2) sum_{j<d} j^4
                              + (tau^5/4) sum_{j<d} j^5 + o(1).

In fact the entire physical unit-gap address set under the fixed-mass bank law is within o(1) total variation of independent Poisson marks of means a_j at the named positions (multiple marks in a single site have vanishing probability). The optional leading-one bit tends independently to a fair bit.

At d/n^(3/7)→u in [0,infinity), the point process of unit-gap indices j/d converges to a Poisson process on [0,1] of intensity 27 u^7 x^3 dx, and the exact count ratio tends to exp(27u^7/4). In particular the independent-color approximation survives below n^(3/7), but not at this scale. The aggregate count is Pois(27u^7/4), including all exponential moments for bounded u. Above that scale, within d=o(n^(6/13)), the same independent sparse Poisson approximation holds with growing mean mu. The normalized position distribution tends to density 4x^3. The fourth and fifth activity corrections have explicit crossover scales n^(4/9) and n^(5/11), respectively, distinct from the independent-color Bernoulli corrections. Using the exact baseline saddle tau keeps all earlier saddle shifts. At n^(6/13), hard-core pair interaction and mass displacement may both survive; no approximation at or beyond that scale is asserted.

## 1. Hard-core Gibbs to independent sparse defects

The exact Hadamard gap decomposition writes the total Boltzmann generating function as the all-long product times the path independence polynomial P_{d-1} with activities a_j. A long gap j contributes q^(3j)(1-q^j)^(-3); a short gap contributes q^j and has one bank. Thus given fixed d the distribution of short set I is independent Bernoulli with probabilities b_j=a_j/(1+a_j), conditioned on no adjacent successes. The unused optional bit is independent of it and has probability q^(d+1)/(1+q^(d+1)).

Since tau d→0, max a_j=O((tau d)^3), mu~tau^3 d^4/4, and

    sum a_j^2 = O(tau^6 d^7)=O(d^13/n^6)=o(1),
    mu/sqrt(d) = O(d^(13/2)/n^3)=o(1).

Consequently the adjacency-violation probability is <=sum b_j b_{j+1}=o(1). Product Bernoulli and the hard-core law differ by o(1) TV. Independent Poisson(a_j) marks differ from product Bernoulli(b_j) by O(sum a_j²), by per-site comparison and coupling. The independence polynomial satisfies P=prod(1+a_j) Pr(no adjacent)=exp(mu+o(1)). The expansion of a(x)=e^(2x)-3e^x+3-e^(-x) has first terms x^3+x^4/2+x^5/4, and remainder O(x^6). Summing the remainder gives the second display's o(1). The three powers explain the listed scales.

## 2. Fixed mass is harmless on this whole sparse range

Condition on the actual named short set I and optional bit B. At the all-long saddle, the mass is W -2 sum_{j in I}j + (d+1)B plus the sum of three independent weighted geometric separators for each long gap. Relative to the all-long mass of mean n, the mean change is O((|I|+1)/tau), since j<=d=o(1/tau), and variance changes by O(|I|/tau²). All-long variance V~3d/tau².

Choose K=max(ceil(2e mu), ceil(4 log d)); then K=o(sqrt d). Under independent Poisson or Bernoulli marks the tail above K is bounded by (e mu/K)^K, hence O(d^-2) (indeed smaller), and the adjacency conditioning changes this by only a factor 1+o(1). For |I|<=K, every conditional mass law has variance V(1+o(1)), and its target n differs from its mean by o(sqrt V) uniformly, for either B.

The weighted-geometric local limit on this family follows directly as in Hardy's sparse proof, even after deleting |I|<=K sites. In |phi|<=1/d, the remaining 3(d-|I|) geometric factors give the bound (1+c(phi/tau)^2)^(-3(d-|I|)/2); the sum of centered third-moment bounds is O(d/tau³). At |phi|>=1/d a fixed fraction of j<=d have |sin(j phi/2)| bounded away from zero by the geometric-sum estimate. Deleting o(sqrt d) sites leaves a fixed positive fraction, so the Fourier bound (C tau d)^(c d) remains o(tau/sqrt d), even for very small tau. Hence uniformly for every such marked I and B,

    Pr(M=n | I,B) ~ 1/sqrt(2pi V).

Crucially we also control the discarded configurations under the mass conditioning. Since no two short gaps are adjacent, at least one of indices 1 and 2 is long (including the forced final gap for d=2). Its weighted geometric variable has maximal point probability at most 1-exp(-2tau)<=2tau, so every conditional mass point probability is <=2tau by convolution. Relative to 1/sqrt(2pi V) this is O(sqrt d). Thus the tail I>K remains negligible after exact conditioning, despite the small lattice probability. The density ratio for (I,B) under fixed mass therefore tends to one in L1. This proves full discrete TV to the canonical distribution and the fixed-count ratio exp(mu+o(1)).

The all-long coefficient itself has the same uniform local limit, including the optional shift: its factor is asymptotic to 2 exp(tau s)/(sqrt(2pi V)(q;q)_d^3). This can be retained implicitly or expanded using Hardy's centered Bernoulli hierarchy with c=3. The activity correction is additional; it is not one of those even Bernoulli terms.

## 3. Spatial Poisson law

At d/n^(3/7)→u, tau^3 d^4→27u^7. The means a_j ~ tau^3 j^3 uniformly, hence their rescaled intensity measures converge weakly to 27u^7 x^3 dx. Independent Poisson marks converge to the corresponding inhomogeneous Poisson point process; the TV comparison transfers it to the physical address set. The limiting total count is the integral of this intensity. Uniform bounded exponential moments of the total count under fixed mass follow by the same argument with the activities multiplied by any fixed positive fugacity: the canonical partition sum is exp(y mu+o(1)), the sparse local limit and exceptional tail bound still hold, and the fixed-mass probability normalization cancels. When mu grows, independent Poisson law gives count/mu→1 in probability and normalized locations of density 4x^3 by the variance bound for each bounded test function.

Numerical check at n=80000, exact integer coefficients of the two-read and all-long counts:
d=14, log ratio .00000104359 versus exact saddle hard-core log P .00000120883;
d=25, .0000702855 versus .0000762377;
d=50, .01061721 versus .01105828;
d=100, 1.889317 versus 1.978634;
d=125, 9.712709 versus 10.759096 (outside the small-activity regime at this n, tau d=.697). These tests use positive transfer, no saddle inference to produce counts. The limit analysis, not these finite ratios, proves the theorem.

## Three archival mechanisms

* [March S31 full tournament conflict-graph component analysis](https://github.com/eliottcassidy2000/math/commit/52de4df531ae304fd606c400ba524f70b2812e28) distinguishes truly disjoint odd-cycle marks from apparent independence when other cycles bridge them. Here forbidden adjacent marks are explicitly conditioned out, and the summed collision probability bounds that difference.
* [Rare ternary palette defect phase bridge](https://github.com/eliottcassidy2000/math/commit/19cf3a73027408d760ebbed954245c374d337c9e) gives a counterexample to naive independence after imposing a closure constraint. Our exact mass conditioning instead has vanishing total variation effect, proved using all geometric physical sizes and the one-long-site atom bound, rather than guessed from low density.
* [Gilbreath hot clusters geometric lifetimes](https://github.com/eliottcassidy2000/math/commit/a941bed6e2b1a03c628bd205e8c64bbc892df219) retains normalized spatial positions and marks under a rare-column limit. Our spatial intensity is cubic and the marks carry gap addresses; the synthetic observer is not evidence about consecutive primes.

This is a fixed-length sparse coefficient and actual named mark law. It makes no claim about unmarked A000568, unrestricted minimax or an open conjecture.
