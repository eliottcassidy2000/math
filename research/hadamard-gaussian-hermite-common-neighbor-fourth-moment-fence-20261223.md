# Gaussian Hermite plus integer common-neighbor fourth moment: 0.39015 log P rough-core cutoff

23 Dec 2026. Combining [Gauss's actual-prime unique cube-root fence](https://github.com/eliottcassidy2000/math/commit/691aa1adf1ef5a3e0c5650d1496cfc31bf2212be) with the cubic-incidence Gram method. This avoids pricing the third moment solely at the old interpolation nodes 2 and 9; both nodes now move, and the integer common-neighbor residue supplies a fourth moment penalty.

Use exactly the assumptions of the link: an actual full-rank linear cubic squarefree incidence core B with v rows and columns, products in (P,P+H], H<=2sqrt(P)+1, distinct primes and rough cutoff y>=P^(1/4)sqrt(log P). The real Gram M=BB^T has eigenvalues in [0,9], tr M=3v, tr M²=15v, tr M³<=101v+4. No new coverage-to-core assumption is made.

## 1. The optimal continuous cubic-log bound

For a probability measure on [0,9] with first three moments (3,15,101), the Gaussian two-point nodes are

    a=(14-sqrt(79))/3, b=(14+sqrt(79))/3,
    s=a+b=28/3, p=ab=13,
    w=(b-3)/(b-a).

The two nodes and weights (w,1-w) reproduce the first three moments: the annihilator X²-sX+p has expectation zero both alone and times X. The log expectation is maximized *exactly* by this measure, not just bounded by it: interpolate log with a cubic g at a,b, each with matching value and derivative. Hermite's remainder is positive for g-log since log has negative fourth derivative. More explicitly, with R(X)=(X-a)²(X-b)²,

    g(x)-log x = R(x) integral_0^infty dt/[(t+a)²(t+b)²(t+x)].

The coefficients of g in powers 3,2,1 have signs +,-,+, respectively. For an exact proof use the integral representation log x=integral[1/(1+t)-1/(x+t)]dt. The cubic interpolant of -1/(x+t) is
    [R(x)-R(-t)]/[(x+t)R(-t)].
Its cubic coefficient is 1/R(-t), quadratic is (-2s-t)/R(-t), and linear is (s²+2p+2st+t²)/R(-t). The constant term is irrelevant to the signs. Consequently the cofactor bounds tr M'=3m-delta, tr M'^2>=15m-9delta, tr M'^3<=101m+105 (m=v-1, delta<=3) imply sum g(lambda)<=m L+O(1), where L=w log a+(1-w)log b =0.8608287023877498. Already beta0=exp(L/2)=1.5378946200201835, cutoff 0.38722376752626847 log P, improving 0.3827018169. This scalar three-moment optimum is sharp for arbitrary measures, but its atoms need not be realizable by an actual Gram.

## 2. The fourth moment is too large for those nodes

Let A=M-3I be the simple six-regular row graph. Denote t_x=(A³)_xx = sum_{y adjacent x} c_xy, with c_xy=(A²)_xy the number of common neighbors. For neighboring vertices c_xy is an integer and c_xy²>=7c_xy-12, just (c_xy-3)(c_xy-4)>=0. For nonneighboring distinct vertices c_xy²>=c_xy. Since sum_{y} c_xy=36 and c_xx=6,

    (A⁴)_xx=sum_y c_xy²
      >=36+7t_x-72+(30-t_x)=6t_x-6.

Expansion of (3I+A)^4 gives tr M^4>=18 tr M³-1059v. This is a literal integral staircase bound, not a generic moment positivity bound. At third moment 101, the Gaussian measure's fourth moment is s*101-p*15=2243/3, whereas the graph bound requires 759. The difference is 34/3.

The result transfers to every cofactor X: M'=XX^T is produced by deleting one rank-one column contribution from M and then one row/column. Eigenvalue interlacing gives 0<=tr M^k-tr M'^k<=2*9^k for each positive integer k (each rank-one step loses at most the largest eigenvalue to the kth power). Thus
    tr M'^4>=18 tr M'^3-1059(m+1)-2*9^4.

Expanding R=x^4-2s x³+(s²+2p)x²-2sp x+p², the coefficient of tr M'^3 after this substitution is 18-2s=-2/3. Hence use its *upper* bound 101m+105, use the lower bound on the second moment and the known first moment. The exact leading coefficient of sum R is

    (-2/3)*101 + (s²+2p)*15 -2sp*3 + p² -1059 = 34/3.

All removed-row errors are O(1), uniformly (delta<=3). Therefore sum R(lambda)>=(34/3)m-O(1).

## 3. Certified improved determinant bound

For every lambda in (0,9], the Hermite remainder integral is >=
 integral_0^infty [(t+a)²(t+b)²(t+9)]^-1 dt > 0.00057 = 57/100000.
Here is an exact rational rectangle certificate: a<171/100, b<763/100. Use right endpoints k/100, k=1,...,10000 on [0,100], rounding every rectangle down to an integer multiple of 10^-15. Pseudocode (all integers):
    total = 0
    for k=1..10000:
        total += floor(10^15 * 100^4 / ((k+171)^2*(k+763)^2*(k+900)))
    assert total == 579126003577
    assert total > 570000000000
The checked sum is a rigorous lower bound. The remaining tail is positive.

If X is singular the determinant bound is automatic; otherwise combine the cubic and quartic estimates:
    log |det X| <= (m/2)[L-(57/100000)*(34/3)] + O(1).
Thus beta=exp(L/2-(57/100000)*17/3) = 1.5329352341174818, with an absolute constant independent of v and P.
The same integer adjugate argument bounds the inverse norm by Cv beta^(v-1), and actual centered log-prime differences then fit inside o(1) for
    v <= [1/(6 log beta)-eta] log P
      = (0.39015162002277115-eta) log P,
each fixed eta>0 and sufficiently large P. This is a stronger exclusion under the already specified core hypotheses, not a proof that a failed Andrica gap yields such a core.

## Three atlas bridges

- [Common prime height blocker and weighted neighbor cuts](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/common-prime-height-blocker-and-weighted-neighbor-cuts.md): the original prime height argument selects the actual labels; Gram moment relaxations must retain that marked premise.
- [Cubic wheel near triple-root carry](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/cubic-wheel-near-triple-root-carry.md): a critical level requires a separate exact next-digit residue; the old two-node interpolation misses the shifted critical pair.
- [Chart frame one-sided primary cut](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/chart-frame-one-sided-primary-cut.md): interlacing transports the full fourth moment to the cofactor without claiming that the minor has the full cubic incidence structure.

The named common-neighbor integers provide a strictly positive cost on the continuous two-atom optimizer; this is an explicit discrete-to-continuous correction rather than fitting a new free spectral parameter.
