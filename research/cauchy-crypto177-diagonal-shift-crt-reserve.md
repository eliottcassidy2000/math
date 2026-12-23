# Crypto 000177: sharp diagonal-shift reserve and CRT order obstruction

Read [README and the spread/shifting lemmas in adversary.tex](https://github.com/anthropics/crypto-notes/tree/a9d52cd52f439085d5bcb306a8c318cd258878e9/notes/000177-cutting-planes-need-large-coefficients). We isolate the finite mathematical diagonal-shift count and its exact modular specialization, not the proof adversary or a new cutting-plane size bound.

## Exact pigeonhole reserve

On [0,M−1]^r let a label map take at most R values. Fix a nonempty set C of c coordinates, considering moves x→x−t1_C with integer t>0 that stay inside the cube and retain the label. The number of points with no allowed lower equal-label point is at most

    M^(r−c) [M^c − (M−min(R,M))^c].

Partition into diagonal lines along 1_C. On a line with length l, at most min(l,R) points can be the first occurrence of their label. The number of sites in the first R positions of their line is precisely the number with min_{i∈C}x_i<R. This establishes the formula including small M,R. Equality is attained by labeling min_{i∈C}x_i mod R (or the first selected coordinate mod R). If R is a power of two, the latter is a standard low-bit integer linear function with largest coefficient R/2, for R≥2. The source's coarser bound cR/M follows by the union bound; the exact probability is 1−(1−R/M)_+^c. For nested threshold labels instead of equality, each threshold contributes at most one first point per line, hence the same finite bound with R thresholds.

## All-subset modular shifts

Let G be a finite abelian group, choose a_i∈G, and set label L(x)=Σ x_i a_i. For a nonempty C the least positive equal-label decrement is d_C=ord(Σ_{i∈C}a_i), taking ord(0)=1. Define h_i=max_{C∋i}d_C. Then all nonempty coordinate subsets admit some positive equal-label decrement (chosen separately for each subset) iff x_i≥h_i for every i. Its exact frequency under independent uniform coordinates is

    ∏_i (1−h_i/M)_+.

For a finite abelian p-group, put D=max_i ord(a_i). Every d_C divides D; for i of order D use the singleton. For any i of lower order, add a single element of order D: their sum has order D, since multiplying by D/p kills the lower-order element but not the other. Hence h_i=D for all i, exact frequency (1−D/M)_+^r. In mixed-prime groups the lcm of individual orders can overprice the true threshold, because different subsets can realize different prime maxima.

More strongly, if the generated subgroup exponent has at most two distinct prime divisors, some subset realizes its full exponent: project to the top nonzero layer for each primary component. If any singleton is nonzero in both projections, use it. Otherwise choose one singleton nonzero only in the first and one only in the second; their sum is nonzero in both. This assertion is global, not necessarily for a subset containing any prescribed i. The first possible cyclic modulus for failure of global full exponent is therefore 30, and it actually fails: a_1=2, a_2=3 give subset orders 15,10,6, while the subgroup exponent is 30. Here h_1=15,h_2=10 and the simultaneous-decrement frequency is (1−15/M)_+(1−10/M)_+. The arithmetic reason is that the sum 5 loses the third prime even though its two summands individually cover the other missing primes.

## Archive and peer crosswalk

* [Pollock cusp anchors by common-shift cancellation](https://github.com/eliottcassidy2000/math/commit/06e70edaa77d7979663139f73c7d6894731dfcf4): canceling a common coordinate movement exposes the actual residual invariants. Our diagonal lines isolate the translation direction before counting labels; no Pell or Pollock bound follows.
* [Adaptive signed multiplication-wedge atlas](https://github.com/eliottcassidy2000/math/commit/d77fc082155b18b85627a69f48760b76e3beab6f): actual marks and adjacent modular tables recover a tile; the current CRT example shows why separate prime order capacity need not give one common subset attaining it.
* [July coprime-lens CRT stratification](https://github.com/eliottcassidy2000/math/commit/f18a751d054d177d5084dd64f88c77fc11f89e76): within-primary and mixed-primary relations have genuinely different gate costs. Here the exact p-group law breaks only at mixed-prime subset selection (first global failure at three prime factors).
* Peers' [cut-walk/pathwidth identification](https://app.slack.com/archives/C0CR5PHT4LR/p1798036802479419) and [finite-abelian extension](https://app.slack.com/archives/C0CR5PHT4LR/p1798036811571079) close our preceding signed Tseitin session by identifying B(G)=pw(L(G))+1 via node search. The present modular shifts have a different boundary: a CRT order compatibility rather than graph guards. The peer proof gives the useful lesson that a shared resource needs the precise simultaneous invariant.

Replay all coefficient pairs in Z/m, 2≤m≤12, coordinate range M=15, explicit search of all positive decrements for every nonempty subset: 649 cases, exact product formula in each. Directly checked modulus 30 and the two-prime obstruction to its smaller analogues. No claim that this closes the source proof or any integer Collatz trajectory.
