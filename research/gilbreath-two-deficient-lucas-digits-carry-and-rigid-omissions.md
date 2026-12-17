# A carry seam controls two-deficient-digit Lucas packing

This is an indexed-support model, not a result about prime realizability or the Gilbreath apex at 2. It extends the [one-deficient-digit omission circle](https://github.com/eliottcassidy2000/math/blob/015cf9ec14f2d0d769fd79665a7d572d261c0563/research/gilbreath-lucas-single-deficient-digit-exact-omission-budget.md) to a two-digit family whose packing sees the base-p carry.

Let p be an odd prime and let S=[0,k−1]+p[0,l−1] in Z/p², the Lucas support at depth (k−1)+p(l−1). All p² physical starts are available once. To retain at least kl−1 named reports per site, the omitted supports must be pairwise disjoint. Reduce modulo p: each omitted translate meets exactly k residue rows, and in each row it occupies a length-l cyclic interval of the height coordinate. Consequently at most floor(p/l) omissions meet each row, so the total is at most floor(p floor(p/l)/k).

**Balanced family.** If 2≤k<p, l=floor(p/k), and floor(p/l)=k, then the upper bound p is sharp. Write p=kl+r with r≥1. Omit the p starts
```
i(1−pl) mod p², i=0,...,p−1.
```
A start with low index i has height y_i=−li (mod p). In an unwrapped low coordinate extend y_(i+p)=y_i−1; subtracting one is precisely the carry convention needed to describe the same start modulo p². In row j the k contributing height starts are y_(j−k+1),...,y_j. In their reverse order their gaps are l, except possibly one l+1 at the seam. Their span is at most (k−1)l+1, leaving a closing gap at least l because p≥kl+1. All k height intervals are disjoint.

**Rigidity when k=2, l=(p−1)/2, p≥5.** Both depth digits are deficient. The exact budget is p²−p for p−2 reports/site, versus the rounded volume bound p²−p−1. There are exactly p² optimal banks, all translates of one bank.

Indeed, with p omissions each row is met twice. If a_i is the number of omissions with low start i, then a_i+a_(i−1)=2; the odd cycle forces a_i=1. Consecutive heights differ by either l or l+1 modulo p, since no two length-l intervals in the same row intersect. Taking the p consecutive differences including the wrap y_p=y_0−1, their sum modulo p is −1. Thus exactly p−1 of those differences are l+1 and one is l. There are p possible seam locations and p choices of y_0. The displayed bank has no nontrivial stabilizer: any nontrivial translation generates a subgroup containing the shift by p, which would violate one start per low residue. So all p² banks are in its translation orbit. More generally, a prescribed disjoint set extends to an optimum iff it is contained in a translate of the displayed bank. In particular a pair can extend iff its start difference is ±j(1−pl) for some 1≤j<p.

**A compatible pair that raises the budget.** Force omissions at 0 and pl. They are disjoint, but each has low start zero, so no p-bank contains both. They extend to p−1 omissions by adding starts at low positions 2,...,p−2 with heights alternating 0,l. Those added windows never meet the rows 0 and 1, do not wrap, and any two added windows that meet a row occupy disjoint heights there. The read budget therefore increases by exactly one. For p=5, the depth-6 (width-7) mask {0,1,5,6} needs 20 reads normally and 21 with those two stops forced; for p=7, depth 15 needs 42 normally and 43 with the analogous pair.

## Independent replay

Build each translated support as a bitmask and enumerate disjoint banks in increasing start order. At p=5 and p=7 respectively, full enumeration finds 25 and 49 p-omission banks, and largest extensions of the forced pair contain 4 and 6 omissions. Direct pairwise checks of the displayed balanced-style construction for every prime 5≤p<100 and every 2≤k<p with l=floor(p/k) pass all 1,009 cases (the construction alone does not need floor(p/l)=k, but sharpness above does).

Archive routes: [circles and completion geometry](https://github.com/eliottcassidy2000/abstract-structures/blob/main/research/gilbreath-long-cyclic-interval-pure-erasure-threshold.md) suggest treating a partial legal bank as an extension problem; [rotation census for binary windows](https://github.com/eliottcassidy2000/abstract-structures/blob/main/research/gilbreath-cyclic-lucas-exact-bank-census-and-resolution.md) suggests counting all banks rather than just one; [signed modular-table seams](https://github.com/eliottcassidy2000/math/blob/main/research/collatz-two-sided-odd-tables-one-bit-seam-eighth-density.md) motivates recording the carry rather than identifying the digit chart with a product torus. Here the carry is literal; the relation to Collatz is a method analogy only.
