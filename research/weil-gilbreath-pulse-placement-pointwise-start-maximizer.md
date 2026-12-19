# Balanced one-pulse placement maximizes phase counts pointwise

For a fixed number N=A+B of prime positions, put the first A in progression with ordinary gap 2a and shift the next B by 2e from the same progression. For each odd p, each a and each signed e, a placement that minimizes max(A,B) maximizes the number of start residues avoiding zero throughout the block. Thus the two balanced Pascal positions from the [all-depth placement theorem](https://github.com/eliottcassidy2000/math/blob/a7c554c2d9be06482d462a18852c53fa35138d52/research/weil-gilbreath-one-pulse-best-placement-at-every-depth.md) maximize the exact CRT count of starting phases, not just existence of a phase.

If p divides a, the count is p−1 or p−2 independent of placement, according as e vanishes or not. If a is a unit and an arm is at least p, the count is zero. Otherwise put l=p−A, r=p−B, and t=e/a mod p in [0,p). Normalize by 2a and subtract A. The complements of the offset arcs become [0,l) and [t−r,t) cyclically. Their overlap is

    f(t)+f(t+p),   f(x)=max(0,min(x,l,r,l+r−x)).

Here f is the ordinary overlap length and all other lifts are disjoint. At fixed l+r=2p−N both terms are nondecreasing in min(l,r), which is largest for the most balanced placement. This proves the result for each p and hence on CRT products; it also compares the product for two signs when starts are chosen separately. It does not compare their common-start sets or assert actual prime realizations.

If p∤e then varying nonzero a makes t run through all nonzero residues. The overlap summed over every residue is lr (each ordered pair determines one shift), with t=0 contribution (p−N)₊. Therefore the summed phase count over nonzero a is (p−A)(p−B)−(p−N)₊, extending the [unequal-arm formula below N](https://github.com/eliottcassidy2000/abstract-structures/blob/6f8883dfd6899ceddc920a678a6e29be5667de4c/concepts/local-update-global-read/filtration-one-bin-two-seam-saturation.md). At p=13, N=16, t=2, arms (4,12) give one phase, and (8,8) give two. Direct residue enumeration verified the formula and balancing inequality in all 75,592 instances with odd p prime through 31, 1≤A,B<p, and 0≤t<p.
