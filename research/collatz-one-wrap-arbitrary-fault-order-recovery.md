# One-wrap exact merger-order recovery with any fixed number of product faults

**Proved on both rails.** For any number G of hidden merger scales and any fixed e≥1, choose a new bank of actual finite signed mergers. In an aperture asymptotic to the square root of the minimum order, with only one wrap, the fixed optimum is (2e+1)(2G−1) distinct literal cells. The adaptive optimum is log₂(2G)+e log₂ log₂(2G)+O_e(1). Both optima have the same form whether one wants the exact order or only zero versus two broken gaps. This chooses a new bank and does not answer the exact two-fault budgets on the old 30-wrap placement.

## Give the first strip enough slack

The [actual scaled mergers](https://github.com/eliottcassidy2000/math/blob/557e25d86d3feddf3d8c5634a5f9e3020543e1f2/research/collatz-actual-mergers-unbounded-bit-position-square-aperture.md) come from multiplying the first unhalved odd update by D=4^k. Both original histories thereby gain 2k first halvings, hence preserve their 0/2 break counts, equal elapsed time, and actual common endpoint. At the first shortcut, the orders now have gap 12D, with smaller order in class D(r−s)+s mod 1536D, where s=±1 and r=297 or 1227. Conversely every sufficiently large smaller order in this class occurs.

Choose D≥4 and 10D−1≥2e(2e+1). Set δ=10 on plus and δ=11 on minus, and put d=δD−s, so 2e(2e+1)≤d<12D. Choose z such that
```
D z²+z ≡ r−s+δ (mod 1536).
```
This always exists: the right side is zero mod 3, so set z=0 mod 3, and the left side is a bijection modulo 512, because its difference at two inputs is their difference times an odd number. Lift to z_i=z+1536(t+i), put x_i=D z_i and m_i=x_i(x_i+1)−d. Direct substitution gives the required smaller-order class. For any sufficiently large t, these give G actual equal-time merger pairs; the order band can be arbitrarily narrow relatively.

At each pair the 2e+1 different products (x_i−a)(x_i+1+a), a=0,…,2e, lie inside [m_i,m_i+12D). At the gaps between pairs, take 2e+1 distinct diagonals just above x_i+2; they are below x_(i+1) since the spacing is 1536D (or one may increase the progression step if needed), and separate the adjacent ranks. All products fit at asymptotic square-root radius and all usable products there are below twice the least order for large t. In particular these are physically distinct *product* reports, not identical products read at transposed addresses. For e=2, D=4 works: x_i≡1160 (plus) or 204 (minus) mod 6144, and d=39 or 45 respectively.

## Sharp budgets and the interval bound for noisy class leaves

Remove the known product parity; each report is a rank threshold. An adjacent opposite-class pair needs 2e+1 differences in a fixed bank, and the two classes alternate through the sorted list. Each threshold can distinguish just one adjacent pair, proving both fixed bounds, attained by the cells above.

For the adaptive upper bound, [Rivest–Meyer–Kleitman–Winklmann–Spencer's comparison search](https://people.csail.mit.edu/rivest/pubs/RMSKW80.pdf) finds the exact rank with log₂N+e log₂ log₂N+O_e(1) comparisons at N=2G for fixed e. Supply the first 2e+1 requests of any threshold via fresh physical cells. Further occurrences are simulated with the known truthful majority, so they do not add any false reply to the simulated transcript or cost any new read.

For a lower bound even for class-only, fix an adaptive reply string and inspect the comparison thresholds on that path. Let the mismatch count be a function of the candidate rank. Crossing a cut to the right adds one mismatch for each reported yes on that cut, and drops one for each reported no. The sublevel set of ranks with at most e mismatches has at most e+1 interval components. Indeed, exiting each component to the right before the last one requires a different reported yes on a cut crossed at that exit; at any rank in the last component all such yes reports are mismatches. This argument permits multiple simultaneous reports at a cut, since a net positive change requires at least one yes there. At a leaf that decides the break class, each component contains at most one rank, since adjacent ranks have opposite classes. Pad a depth-q decision tree with ignored dummy queries. Each input occupies Σ_(j=0)^e binom(q,j) distinct transcripts, where the first differing position of two error sets makes their transcripts differ. Thus N Σ binom(q,j) ≤ (e+1)2^q, giving q≥log₂N+e log₂ log₂N−O_e(1). The exact-order case only strengthens the factor e+1 to one.

This extends the [distance-12 one-fault result](https://github.com/eliottcassidy2000/math/blob/cb2b40fc4a933d3f6d9d177b7deb0ec52f029e04/research/collatz-one-wrap-fresh-bank-full-order-square-root-aperture.md) without assuming access to repeated physical reports or a theorem about infinite Collatz behavior.
