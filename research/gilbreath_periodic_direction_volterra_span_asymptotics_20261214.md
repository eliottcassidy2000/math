# Spectral growth of the minimum span for repeated Gilbreath turns

Let n be the number of positive integer gaps and prescribe the first k<n spatially constant strict comparison rows as the prefix of (R^a L^a) repeated, a>=1. The remaining rows may be required to tie. Let S(n,k) be the smallest total gap span. This is an integer tape budget, not a statement of prime occurrence.

**Result.** Put V f(x)=integral from 0 to x of f(y)dy on L2[0,1], d=2a, and alpha=||V^a||^(1/a). There are strictly positive d-periodic constants A_s such that for fixed missing depth ell>=0,

    S(n,n-1-ell) ~ n! alpha^(n-1) Σ_(h>=ell) A_((n-1-h) mod d) alpha^(-h)/h!.

Here the ratio tends to one, with the prefactor evaluated in the displayed phase of n. In particular the factorial-normalized root rate at full depth is alpha. Alternation (a=1) gives 2/pi about 0.636620. Double turns (a=2) give 1/beta about 0.533304, where beta is the first positive root of cos(beta)cosh(beta)=-1. For long blocks alpha~e/a. These describe equal R/L balance but different exponential rates on top of the factorial growth.

## The transfer from permutations to a positive operator

Use the [exact descent weights](https://github.com/eliottcassidy2000/math/commit/0a456b8e679f5b0e9e880a6470d107572e54f802) and the [integer inverse and span formula](https://github.com/eliottcassidy2000/abstract-structures/commit/6a68a2f4a2f581ab2071cbe983a9485f91e14d00). If p_r is the probability that r+1 independent continuous uniform labels have the prescribed r consecutive inequalities, then the number of qualifying permutations is (r+1)!p_r. Thus

    S(n,k) = Σ_(r=0)^k (n)_(r+1) p_r,

where (n)_j is the falling factorial. It matters that this is not a binomial transform of the probabilities.

Update the unnormalized density of the last label from left to right. An R inequality updates by V*, an L inequality by V. One period is therefore K=V^a(V*)^a, a compact positive self-adjoint operator with a kernel strictly positive on (0,1)^2. Its top eigenvalue lambda=||V^a||^2 is simple with a positive unit eigenfunction phi: the Rayleigh quotient is improved by replacing a sign-changing eigenfunction by its absolute value, and kernel positivity makes a nonnegative eigenfunction strictly positive. Simplicity then follows by orthogonality. The rest of the spectrum is bounded by some lambda_2<lambda.

For r=dt+s and U_s the operator product of the first s comparisons of a period, p_r=<1,U_s K^t 1>. Thus p_r/alpha^r tends, along each residue, to

    A_s = alpha^(-s)<1,U_s phi><phi,1> > 0.

The ratio is bounded above and below uniformly for all r (including the finitely many short prefixes). For fixed ell, write h=n-r-1 after dividing S by n!alpha^(n-1). The terms are bounded by a constant times alpha^(-h)/h!, a summable sequence. Dominated convergence along each n residue proves the formula. If k tends to infinity with n-k also tending to infinity, the last term alone gives S(n,k)~(n)_(k+1) p_k: dropping j indices from k costs at least (n-k)^j in the falling factorial, while the probability ratio is bounded by a constant times alpha^(-j). This explains why truncating a fixed fraction of rows and truncating finitely many rows have different prefactors.

## Values and a long-block check

For a=1, the eigenproblem for K is -u''=lambda^(-1)u, u(0)=u'(1)=0. For a=2 it is u''''=lambda^(-1)u, with u(0)=u'(0)=u''(1)=u'''(1)=0: differentiate the composition V^2(V*)^2. Set beta=lambda^(-1/4); the boundary determinant is proportional to 1+cos(beta)cosh(beta). The top eigenvalues in the two cases give the rates stated above.

For general a, the kernel of V^a is (x-y)_+^(a-1)/(a-1)!. Scale x=1-u/a and y=v/a by isometries into L2[0,infinity) and extend the transformed kernel by zero. After multiplying by a!, the kernel is (1-(u+v)/a)_+^(a-1). It tends in Hilbert-Schmidt norm to exp(-u-v) by domination with exp(-(u+v)/2) for a>=2. The limit is rank one with norm 1/2. Thus ||V^a||~1/(2 a!), the classical iterated-Volterra asymptotic (see [Eveson, original paper](https://jot.theta.ro/jot/archive/2003-050-002/2003-050-002-010.pdf)), and Stirling gives alpha~e/a. Here the asymptotic controls run length; the spectral powers above control width with run length fixed.

An independent last-rank dynamic program through 101 labels gave the per-letter ratios 0.6366197724, 0.5333037332, 0.4494840645, 0.3860598620 for a=1,2,3,4. At length r add a new final rank j (zero-based); sum previous weights at ranks i>=j for R or i<j for L and divide by the new length to keep permutation probabilities. This replay tests the constants, not the convergence proof.

The comparison is to the [one-direction simplex budget](https://github.com/eliottcassidy2000/math/commit/626101806c8f0bc32dadbd04f1325c2ba12982ff): at full depth the no-turn span is 2^n-1, not factorial. The all-row sign assumption matters; [within-row mixed signs](https://github.com/eliottcassidy2000/math/commit/77210675b04e500be242ca39c692336d3ffaee9a) can move the optimum away from all row minima equal to one. None of these estimates anchors a claim at the prime-3 wall.

## Periodic extension of the alternating location law

[Ramanujan's alternating case](https://github.com/eliottcassidy2000/math/commit/2e1fde0eb6990c7d5b0f016edcd9f4a1784f9667) tracks both a length unit's depth and its location. The same two reads have a joint limit for every a. Pick a uniform unit from the cheapest n-gap tape with k=n-1-ell, counting each unit by its integration path. Let h=n-1-r for a unit from depth r, and scale the index of the source gap by n. Along a phase n-1 mod d, the joint limit is independent: the mass at h>=ell is proportional to A_((n-1-h) mod d) alpha^(-h)/h!, and the spatial density is phi(x)/integral phi, with the reflected eigenfunction if the tape starts with L^a.

To see the spatial read, condition on the depth r=dt+s. The density of the first continuous label given the specified inequalities is (K^t U_s*1)(x)/p_r. Simplicity and the spectral gap give convergence in L2 to phi/integral phi, independently of s. Conditional on any relative permutation of r+1 labels, the actual uniform order statistics keep their usual distribution. The first label's rank divided by r+1 is within o(1) in mean absolute error of the first continuous label, uniformly in the rank (the usual uniform order-statistic variance is at most 1/(4(r+3))). In the tape path, these ranks are placed into a uniform (r+1)-subset of the n sites. With h fixed, at most h sites are omitted, so the normalized tape index differs by O(h/n) from the normalized rank. Finally the factorial bound on the depth weights gives tightness in h; combine the conditional limits and sum over h. For a=1 and an initial R, the spatial density is (pi/2) sin(pi x/2), recovering the reflected alternating law. For a=2 the spatial density is the normalized positive clamped-free beam eigenfunction instead.
