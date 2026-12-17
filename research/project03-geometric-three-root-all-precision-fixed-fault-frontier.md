# Project03: exact fixed fault-bank frontier for three geometric roots

At every prime, consecutive observations attain the best distance at **every bank size and every uniform precision**, not merely at the Singleton-bound corner.

Let p be prime, g>1 an integer, L=v_p(g-1), with L≥1 for odd p and L≥2 for p=2. Read f(g^n) at distinct nonnegative times, for f(X)=c0+c1 X+c2 X² with p-adic integral coefficients. Recover the coefficient vector mod p^t, t≥1, from reports modulo p^(t+2L+B). Assume B≥0 for odd p and B≥1 for p=2 (the clean precision floor). Write B=2a or 2a+1.

For m≥2 let C(m) be the largest bank size that can force every m+1 surviving reads to determine the target. Then

| Residual precision | C(m) |
| --- | --- |
| B=2a | p^a (p floor(m/2) + (m mod 2)) |
| B=2a+1, odd p | p^(a+1) m |
| B=2a+1, p=2 | 2^a (2m - (m mod 2)) |

For N≥3 the best target distance is N minus the least m≥2 with N≤C(m). The least fixed size for e wrong replies and h flagged erasures is the least N≥d+2 with N≤C(N-d), where d=2e+h+1. In every case take times 0,…,N−1, so the minimum height for that size is N−1. This is a fixed-bank theorem, not an adaptive or unknown-root result.

## What an ambiguous set of samples looks like

Call a set bad if the reports on it do not determine the target. Zero, one or two samples are always bad: take a monic polynomial of degree at most two vanishing at those nodes, times p^(t−1). For three or more times let j be the smallest valuation of any pairwise time difference (depth of their common residue). In this depth-j residue class:
- If at least three children are occupied, choose one time per child. The largest Lagrange denominator valuation is 2L+2j, exact by v_p(g^u−g^v)=L+v_p(u−v).
- If exactly two children are occupied, let b be the minimum pair valuation within either child, with singleton minimum infinity. Select a pair achieving b from one child and any time from the other. The largest denominator valuation is 2L+j+b.

These tests are necessary as well as sufficient without assuming that a rectangular inverse has a best square minor. If 2j>B choose any two sample times u,v; their monic quadratic (X−g^u)(X−g^v) has value divisible by p^(2L+2j) at all nodes. If exactly two children and j+b>B, choose u,v in opposite children; the same quadratic vanishes to precision at least 2L+j+b everywhere. In both cases multiplying by p^(t−1) gives indistinguishable reports but a different coefficient target. Thus the bad configurations are precisely:
1. one class at depth a+1;
2. for some 0≤j≤a, the union of up to two classes at depth B−j+1, in distinct children of one depth-j class.
Every bad set is contained in such a configuration, and every subset of one is bad. This also covers pairs: if their common depth is ≤a, choose the two deep classes containing them.

## Universal bound and consecutive construction

**Even B.** In each of p^a depth-a classes, the two largest child counts have sum at most m (pad with zeros). If the second largest is s≤floor(m/2), the total is at most m+(p−2)s. This gives the stated bound. For consecutive times up to the bound, depth-(a+1) counts are at most floor(m/2)+1. At the bound with odd m exactly the first p^a classes receive the extra one, hence there is just one extra child per parent. At shallower j<a the depth B−j+1 is at least a+2, with count ≤floor(m/2). Both bad patterns have size at most m.

**Odd B, odd p.** Each depth-(a+1) class contains at most m, giving the bound. At consecutive times all depths ≥a+2 have at most ceil(m/p) observations. Twice that is ≤m for every m≥2 and p≥3.

**Odd B, binary.** With counts x,y in the two children of a depth-a class, x,y≤m. The two largest grandchildren (one on each side) have counts adding to at least ceil(x/2)+ceil(y/2). Thus x+y≤2m, with equality impossible for odd m. Consecutive times at the bound reach (m,m) for even m, (m,m−1) for odd m, in each depth-a class. The grandchildren are as even as possible, and ceil(x/2)+ceil(y/2)≤m. Shallower forks use classes of depth at least a+3 and their paired count is also ≤m, since 2ceil((2m−(m mod 2))/8)≤m.

All shorter consecutive banks inherit the bound. Taking a maximum bad set gives the distance formula: agreement of two target-distinct inputs is bad, and every bad set has an explicit witness pair. As a small independent check, direct enumeration of triple-free masks on consecutive banks matches the table in 299 cases (p=2,3,5,7, B up to 5 from the clean floor, N=3…15).

At binary clean precision (B=1), this recovers the fixed 2d or 2d+1 law. One extra bit (B=2) removes the parity surcharge entirely: capacity is 2m. At B=3 the capacity is 4m−2(m mod 2), and at B=4 it is 4m. The parity surcharge at odd B comes from the same named fork, not the sum of independent loss estimates.

## Where the transfers happened

- [Uniform precision at the Singleton corner](https://github.com/eliottcassidy2000/absolute-shtuka/blob/ebb63894e5298e683160959114624ae25a47842e/sources/project03-geometric-rank-singleton-bound-precision-all-primes.md) supplies the exact Lagrange cost. Keeping both branches of a first-separation fork gives the whole rank-three frontier.
- [Marked residue-tree Smith layers](https://github.com/eliottcassidy2000/math/commit/e89af5ec9fe113a652735599f5f2b884fe56a005): a common frame lets the bad-set witness be an actual monic coefficient lift, not just separate local collision counts.
- [Across-fold Rule 30 seam](https://github.com/eliottcassidy2000/math/commit/830a3e0a544bacc63ea0ad4ff0d84c9bc95952f7): in the binary odd-precision case the obstruction really is a cross-fork sum of two child maxima, invisible to each child cap separately.
- [Guarded ternary Ferrers allocation](https://github.com/eliottcassidy2000/math/commit/e902889af448c3e84dd6b3887a47cc4b0d78702b): distribute a remainder across marked parents before allowing it to recur within one parent. Consecutive banks do this automatically by base-p digits.

Scope: the recursion here is a finite residue-tree computation. It does not invoke Kleene's recursion theorem to obtain a mathematical fixed point, nor does it construct an absolute shtuka.
