# Distinct Gilbreath reset probes: sharp fixed error budget with no height cap

[Euler's repeatable bounded-menu reset theorem](https://github.com/eliottcassidy2000/abstract-structures/blob/1c2f2e45dee89bb3e27a99b5dd1e81c1e5ad937c/research/gilbreath-whole-edge-reset-parity-sharp-fault-budget.md) has separate parity banks. When the old edge has a fixed length n, its heights are unbounded, and physical starts cannot repeat, a spaced bank gives a sharper fixed budget. This is the model of nonnegative integer old edges, not necessarily prime-realizable edges. A known total height bound would change the answer.

## Exact distance for any prescribed distinct bank

Take nonempty Q of distinct positive integer starts. For a hidden edge a=(a_0,…,a_(n−1)), one report is the entire unsigned carry vector obtained by repeatedly applying f_h(x)=|x−h| with h=a_j. Regard the bank of reports as a code, counting whole-vector disagreements.

Let M(Q,n) be the greatest number of starts in Q that some common prefix of at most n−1 folds sends to one *positive* carry c. Then the code's minimum distance is exactly |Q|−M(Q,n). In fact, if two old edges differ first at position j, their reports can agree only at starts whose common prefix carry is c=(a_j+b_j)/2. If it is not a positive integer there are no matching probes. Conversely choose the two heights c−1 and c+1 at that one gate and the same suffix. Every probe reaching c agrees for the entire report. Thus the worst code collision can always be witnessed by a single old-height edit. If public old parities are given as side information, the *worst case over parity words* is unchanged: the single-edit witness has the same parity word.

## Optimize over arbitrarily spaced banks

Write m=|Q|. At least ceil(m/2) probes share a parity. Select r=min(n,ceil(m/2)) of them; whenever two current carries are distinct, fold at their integer midpoint. Every current carry has the same parity, so this choice exists. A fold never splits an already-merged group. After at most r−1 folds they have merged, and if the final step merges a distinct pair its common carry is positive. A singleton starts positive as well. This proves M≥r for *every* bank.

For equality, choose the parities as balanced as possible. Choose q_1>0 and each q_i>(n!+1)∑_(h<i)q_h of its assigned parity. Such numbers satisfy no nonzero integer relation with all coefficients at most n! in absolute value. If n+1 or more distinct starts reached the same positive c after j≤n−1 folds, each is a signed sum of the j shared heights and c (successively undo the absolute values). The signed row matrix has at most n columns. Pick a minimal dependent set of its rows. By a determinant of a nonsingular square minor, it has a nonzero integral relation with each coefficient bounded by n!: use the signed maximal minors of a full-rank submatrix with one extra row, and expand them. Applying that relation to the corresponding starts is impossible. Also no fold can merge different parities. Therefore the optimized distance is
```
d*(m,n) = m − min(n,ceil(m/2)) = max(m−n,floor(m/2)).
```
This is an exact statement for an unlimited positive start menu (and is attained in any bounded menu containing the displayed construction).

To correct t arbitrary wrong whole-edge reports and e erasures with fixed fresh probes, the code must have distance at least D=2t+e+1. This necessity follows by erasing differing coordinates and splitting remaining discrepancies between two possible true reports; sufficiency follows from the triangle inequality on the undeleted coordinates. Consequently the sharp number of probes is **D+min(n,D)**. For example at n=3 with two wrong reports and no erasures, eight starts suffice and seven never suffice. At n≥D the budget agrees with Euler's repeated bounded-menu fixed budget 2D, though the physical mechanism is different.

## Dense menu versus spaced menu

For the bank Q={1,…,B} the exact distance is B−min(ceil(B/2),2^(n−1)). The upper bound on collisions follows from parity plus the at-most-two inverse choices of every fold. To attain it, take a consecutive same-parity block of m=min(ceil(B/2),2^(n−1)) probes and contain it in a same-parity block of length 2^(n−1), using virtual probes outside the menu if needed. Folding the larger equally spaced block at successive midpoints halves the number of distinct heights each time. The final pair is distinct before the last fold, so the common carry is positive (for n=1 use a singleton directly). Virtual probes only define centers; they need not be queried.

At n=3 there is also a simple exact rule for arbitrary finite Q. Four probes coalesce after at most two folds iff they are of the same parity and can be split into two distinct pairs of equal sum. Necessity: a fourfold fiber must use both first-step preimages of each of the two second-step preimages, so the two original pairs have the same midpoint. Sufficiency: fold at that midpoint and then at the midpoint of the two resulting radii, which have the same parity. The final carry is positive. Thus for n=3, M is max over parity classes of min(3,the class size), raised to 4 exactly when the equal-sum pattern occurs. For Q=(1,2,3,4,7,8,15,16) neither parity class has two disjoint pairs of equal sum, and d=5. Querying the eight consecutive starts 1,…,8 instead gives d=4. This is a concrete fresh-probe two-error distinction at the same bank size.

## Independent archive draws

* [One-way pointed-tournament trades](https://github.com/eliottcassidy2000/math/blob/5f84e223f4dce71ee5a0bab6974e178f007e2a8a/05-knowledge/results/session275_exact_selection_20261111/switches/PROOF.md) give independent additive controls by annihilating all pair interactions. Here probes are separated by excluding small integer dependencies, not by annihilating matrix cross terms.
* [Erdős #40 dissociated shift profiles](https://github.com/eliottcassidy2000/math/blob/5f84e223f4dce71ee5a0bab6974e178f007e2a8a/05-knowledge/results/shannon_erdos40_dissociated_profile_polytope_and_signed_holonomy_20261212.md) use the absence of signed relations to force forests. Our signed reverse-carry rows use a stronger bounded-coefficient variant and a rank obstruction.
* [Rule 30 tournament-tail observers](https://github.com/eliottcassidy2000/math/blob/5f84e223f4dce71ee5a0bab6974e178f007e2a8a/05-knowledge/results/hardy_a000568_verified_frontier_20261211.md) distinguish exact full history from ordinary compressed observations. Here the full report distance is sharper than parity alone and changes when repetition and spacing change.
