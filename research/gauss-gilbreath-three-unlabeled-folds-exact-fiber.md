# Three unlabeled adjacent fold probes: exact ambiguity and modular repair

Extends [Euclid's two-fold formula](https://github.com/eliottcassidy2000/abstract-structures/blob/5f6be85363e8d09bfde339639f9ba404792d4840/abstract-concepts/gilbreath-unordered-two-fold-probes-exact-fibers.md). Use three consecutive positive launch gaps on the same old front, and record the multiset of their running heights at each depth without cross-depth labels. Suppose 1≤old heights≤H and the old length is n. Put L=floor((H−1)/2). The largest possible fiber, over choices of the three adjacent gaps and observed rows, is exactly
```
2^(n−floor(n/(L+1))).
```
Unlike the two-adjacent-probe problem, these ambiguous old values have the **same parity**. If an old residue mod M is also stored at every depth, the exact criterion for universal recovery is
```
M/gcd(M,2)>L.
```

Proof. Until a collapse, the unordered running triple is {s−1,s,s+1}. Folding at x gives either another adjacent triple centered at d=|s−x|≥1 or, for x=s, the nontriple multiset {0,1,1}. In the latter case the two distinct heights stay adjacent under all later integer folds, with multiplicities one and two. The multiplicities give their labels thereafter, and their labeled distances determine x (subtract the two squared distances to solve a nonzero linear equation). No later choice is hidden.

On a triple-to-triple step the only candidates are x=s−d and x=s+d. Both are allowed precisely when 1≤d≤s−1 and s+d≤H. At every ambiguous step the center strictly decreases. If a run of ambiguous steps starts by s→d then 2d+1≤s+d≤H, so d≤L, and the number of steps in that entire run is at most d≤L. A row of n steps therefore has at least floor(n/(L+1)) unambiguous steps. The choices at distinct ambiguous steps are independent because the entire next unordered state is the same. For L≥1 equality is obtained by launching with center L+1 and following L+1→L→⋯→1, then resetting to L+1 via x=L+2; repeat and truncate. The reset has a single admissible old value and L+2≤H. If L=0 no ambiguity is possible.

The reflection alternatives differ by 2d with 1≤d≤L; every such d occurs in the attaining cycle. Hence residues resolve all choices exactly when no d≤L has M|2d, giving the modular criterion. Parity alone never resolves a reflection. Note the contrasting cutoff from two adjacent gaps: their midpoint is half-integral, ours is integral.

A broader structural fact: for any finite real multiset U and two distinct pivots x,y, equality of the unordered distance multisets holds iff U is symmetric about (x+y)/2. The equality of second distance moments first forces x+y=2·mean(U). Write x=c+a,y=c−a around that mean. The difference of their 2j-th distance moments is a linear combination of odd central moments, with the top one (order 2j−1) having nonzero coefficient. Induction makes every odd central moment zero, hence the finite measure equals its reflected measure (interpolate on its finite support). The converse is direct. This identifies the exact symmetry that loses a label, independent of the three-launch special case.

Replay: caps 2,…,7, lengths 1,…,6, centers 2,…,H+2, enumerating all height rows and grouping full multiset outputs. All 1,639,176 rows agree with the formula. The three archive lenses are the two-tape Pythagorean distance wedge, parity-versus-rotation seam registers, and first-hit versus full-front visibility. This is a synthetic full-row read, not access to multiple actual next primes at one base.