# The magic-square 5 and 6, and how named transversal overlap changes the count

[The source, Theorem 1 and §§1–3](https://hexagonmath.org/pdf/2612.02747v1) gives (M_nsim(n^2)!(n/e)(6/pi)^n n^{-5n}), with **n in the numerator**. The exponent 5 is four powers from variance of labels of size (N=n^2), plus one from the n cells in a line. The six is (12/2) in the Gaussian normalization (2pi n	au^2=(pi/6)n^5(1+n^{-2})), where (	au^2=N(N+1)/12). The separate (e^{-1}) comes from a fourth-cumulant correction; the standardized fourth moment (9/5) appearing there is not another constraint count. These are separate from [the exact order-five opening of the diagonal repair lattice](https://github.com/eliottcassidy2000/math/blob/5121dcaafa50268c7ad7ec2eac7fdf162b40d136/research/magic-square-five-variance-and-diagonal-repair-lattice.md).

## A marked-overlap extension of enumeration

Take a fixed q permutation transversals (P_1,ldots,P_q), prescribing the mean line sum on each in addition to all row and column sums. Assume each transversal has at least (epsilon n) **exclusive cells** not on any of the others, for a fixed (epsilon>0). Write (B_{ij}=|P_icap P_j|-1) (in particular (B_{ii}=n-1)). The number is asymptotic to
```
(n²)! · e^(−1) · n(2πnτ²)^(1−n) · (2πτ²)^(−q/2) · (det B)^(−1/2).
```
Uniformity is for fixed q and ε. This is an extension of the enumeration proof, not of the sampler.

Here are the needed changes to the source's Fourier proof, to distinguish the claim from merely applying its covariance formula. Centered transversal indicators are orthogonal to the row-column subspace, and their Gram block is exactly B. The exclusive cells lower-bound the uncentered quadratic form by εn times the squared norm of the transversal coordinates; the centering removes at most q times that squared norm. Thus the eigenvalues of B are Θ(n). The extra Gaussian projection has diagonal entries O(1/n) on O(n) marked cells and O(1/n³) elsewhere, by applying (B^{-1}) to the centered indicator row at each cell. The squared-leverage sum remains asymptotic to 4, while the trace adds only q. The source's pairing argument, small-box fourth cumulant and Gaussian shell bounds therefore give the same limits P₂/n→2 and P₄→12 and the same factor e^(−1). Its modulus-one test is still exact: compare any two rows in a column avoiding the at most 2q forbidden transversal positions, then similarly for columns; after anchoring, each transversal has a private cell to test its frequency.

For the noncentral integral, use the source's pair-exchange bound and retained rectangle (§3). Deleting O(log n) rows and columns removes at most O(log n) cells from each transversal. If a transversal frequency is large, choose a fixed fraction of its retained **exclusive** cells and pair them with unmarked cells forming a partial matching on retained row and column indices. This is possible greedily because q is fixed and at most q cells per row or column are excluded by the marks. As in the original pairing, only boundedly many cells per row or column of the retained rectangle are removed. The large row or column cases likewise avoid only boundedly many marked positions per line. In every case the pair estimate saves exp(−c n), with c>0 depending on fixed parameters. The remaining conditional integral is exactly the unmarked retained-rectangle estimate in the source; its determinant and chart loss relative to the Gaussian is at most exp(O(log²n)+O(tol² n)), with the near-phase tolerance tol chosen small. The additional fixed q frequencies cost at most a polynomial factor in this comparison. Thus noncentral mass is negligible. All these replacements are uniform under the exclusive-cell condition.

For two transversals differing at s positions, (det B=s(2n-s-2)). If (s/n	o ain(0,1]), the fraction of semimagic arrays satisfying both is
```
6/[π √(a(2−a)) n^5]  (asymptotically).
```
The ordinary diagonals give a=1. A linear shared segment changes the **constant**, not the five. Counting two independent marginal tests would miss this factor.

## Almost identical lines do not have a Gaussian difference

If s is fixed, the difference lives on just 2s cells. For the unconditional uniform permutation of [N], the exact event that two disjoint s-cell sets have the same sum has probability
```
A(2s−1,s−1)/[(2s−1)! N] + O_s(N^−2),   fixed s≥2,
```
where A is an Eulerian number. This is not a claim about conditioning on semimagic. With replacement the count is the coefficient of (z^{s(N-1)}) in ((1+z+cdots+z^{N-1})^{2s}), after reversing the labels in one group. Inclusion-exclusion yields the stated coefficient of (N^{2s-1}). Imposing a repeated label alongside the equal-sum relation imposes two independent equations for s≥2, so removing repetitions changes that count by only O_s(N^(2s−2)). For s=2 the exact probability is ((2N-5)/(3(N-1)(N-3))) for even N and ((2N-1)/(3N(N-2))) for odd N, for N≥4. Indeed, two different unordered pairs at a given sum are disjoint; sum (4c(c-1)) over the numbers c of pairs per sum and divide by (N(N-1)(N-2)(N-3)). The leading 2/3 is a finite four-cell effect, not obtained from the two-line Gaussian determinant.

Archive transfers: the [Lo Shu contact grid](https://github.com/eliottcassidy2000/math/blob/54b5e824d383034ae0a4d731827fb76ecee6714c/05-knowledge/results/chanpak_magic_balance_20261117/SQUARE_PHASE.md) requires square arithmetic on the same marked array rather than counting permutations; the [tetrahedral cube's six midpoints](https://github.com/eliottcassidy2000/math/blob/b09cb5faada9a8ed641dc4c61ee822098b9470c7/05-knowledge/results/tetrahedral_switch_signed_collatz_20261203/README.md) are a separate geometric six; the [four-link budget census](https://github.com/eliottcassidy2000/math/blob/863acee09cf1593f2421680a57d2dd04f925bca9/research/erdos600-four-link-forbidden-mask-census-and-sparse-rule.md) likewise separates named overlap from independently counted marginals, but imposes unimodularity instead of this covariance.
