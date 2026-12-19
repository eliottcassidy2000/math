# The pendant reset quotient is forced below the first core coefficient

This extends the [bicyclic semigroup test](https://github.com/eliottcassidy2000/math/blob/6826d1f829b572e09da3a9993e477fd221f794ff/research/gauss-bicyclic-reset-smoothing-exact-semigroup.md) and the [two-box construction](https://github.com/eliottcassidy2000/math/blob/0e82fa6496c10da3b59976203649c543e829c7f9/research/euler-bicyclic-pendant-gap-smoothed-by-two-boxes.md). Use a connected simple bicyclic core of minimum degree two, pairwise-coprime labels a_v>1, and edge-product marginals. Let Q be its least root polynomial, S its vertex-label semigroup, and s the smallest positive element of S. Attach a pendant path R—p—q with two new coprime labels p,q>1, and put L=pq. The least root polynomial of the resulting system is

    P = Q [p]_(z^R) [q]_(z^p),      [b] = 1+z+...+z^(b−1).

The correction is a nonzero real polynomial C such that PC has nonnegative coefficients. Shifts may be removed, so take C(0)>0. The degree of C is the overhead above the root-count span.

## A divisibility and positivity lemma

**If d=deg C and d+1<min(s,L), then C=[p]D for a coefficientwise nonnegative polynomial D.**

Set A=[p]_(z^R)Q/(1−z). The core formula gives A(0)=1 and support contained in S, whether or not its coefficients are all positive. Thus

    PC = (1−z^L) A · (1−z)C/(1−z^p)

agrees with the formal series B=(1−z)C/(1−z^p) through degree d+1. Those coefficients of B are therefore nonnegative. Put H=(1−z)C. The last coefficient of B through d+1 in each residue class mod p equals the sum of all coefficients of H in that class; if the class has no such index its sum is zero. All these sums are nonnegative, but together they sum to H(1)=0. Each must vanish. Hence 1−z^p divides H, and B is a polynomial. Its coefficients were already tested for nonnegativity, and B=C/[p] is the claimed D.

This proof applies to arbitrary real corrections, not just reciprocal or nonnegative corrections. The nonnegativity conclusion for D comes out of the first-coefficient test. No degree limit beyond d+1<min(s,L) is used.

## Exact first extra unit, for all p

Assume min(s,L)>p+1 and L∉S. Then the optimum is **p exactly if both L−1 and L+1 lie in S**; otherwise the optimum is at least p+1.

Indeed d<p−1 is excluded by the divisibility lemma, and at d=p−1 the quotient is a constant. Its coefficient at L in PC is negative. At d=p the quotient is a+bz with a,b>0. In

    PC=(1−z^L) A (a+bz),

the coefficients at L and L+1 are respectively b A_(L−1)−a and a A_(L+1)−b, since A_L=A_1=0. Thus both adjacent lengths must be in S. Conversely, if both lengths lie in S, take C=[p](1+z). The identity
     
    [L](1+z)=[L+1]+z[L−1]

and the single-box semigroup theorem prove nonnegativity. When L∈S and min(s,L)>p, the same lower bound and C=[p] give the optimum p−1.

For example with core K₄ minus an edge, p=3, q=4 and core labels (11,13,17,19), the exact overhead is 3: 12 is absent but 11 and 13 are labels. Replacing the labels by (11,17,19,23) rules out overhead 3 because 13 is absent, despite 11 being present.

## Distance version

Suppose L∉S and write r=deg C−(p−1), still in the short-degree range. At L, a nonzero coefficient of D must pair with an element of S among L−1,...,L−r, because the constant coefficient of D contributes a negative term. At L+r, the highest coefficient of D makes the corresponding negative term, and a positive term must come from a length among L+1,...,L+r. This uses D having positive endpoints and A vanishing strictly between degrees 0 and r. Consequently r is at least the larger of the two distances from L to S.

If the nearest semigroup points on both sides are L−k and L+k, with p+k<min(s,L), that lower bound is attained: take C=[p](1+z^k), using
     
    [L](1+z^k)=[L+k]+z^k[L−k]      (k<L).

The symmetric-distance case agrees with the [explicit long-gap family](https://github.com/eliottcassidy2000/math/blob/6e518def59b69e2930626cacda41c0d8992aa9cd/research/weil-bicyclic-pendant-any-even-positivity-overhead.md), but the lower bound applies equally to asymmetric gaps and every core. The distance bound does not assert sharpness for asymmetric gaps or outside the short-degree range.

The reusable point is to separate named residue conditions from the costs of realizing them: a zero total over all residues forces every residue sum to vanish because the earliest observable coefficients have one sign. This is a finite generating-polynomial statement, not an implication about tournament towers or the Gilbreath prime wall.
