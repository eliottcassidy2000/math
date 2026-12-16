# Collatz: what a marked height boundary sees that a smoothing does not

Use the shortcut map T(n)=n/2 for even n and T(n)=(3n+1)/2 for odd n. All times below use this convention. The direct comparison is with the [marked strong-tournament horned-sphere construction](hadamard_horned_sphere_metagraph_20261213.md), the [directed boundary-circle model](https://github.com/eliottcassidy2000/math/blob/90547756b13bd021bdd3b2cf0c02693b37093260/research/collatz-directed-boundary-circles-and-smooth-descent.md), and [Bernstein–Lagarias's parity conjugacy](https://doi.org/10.4153/CJM-1996-060-x). [Alexander's original example](https://pmc.ncbi.nlm.nih.gov/articles/PMC1085500/) concerns a *wild embedding*, not exotic differentiable structures on the intrinsic sphere. The transferable distinction is between a coarse invariant and a marked embedding/transition, not an identification of the two geometries.

## 1. Attach the Archimedean end without collapsing the parity boundary

Write q(n)=(w_0,w_1,...) for the successive parities of T^j(n) and take the closure X of (q(n),1/n) in {0,1}^N × [0,1]. Its only new points are the full parity boundary {0,1}^N × {0}. Indeed each length-t word corresponds to one residue class modulo 2^t, hence occurs at arbitrarily large integers. One elementary proof is to compare the two lifts of a residue mod 2^t: the first t bits agree, and their t-th outputs differ by the odd number 3^s, so the next parities are opposite. The finite-n points are isolated. T extends continuously as the shift at the boundary, since T(n)≥n/2.

At fixed t the affine output on a cylinder is
```
2^t T^t(n) = 3^(s_t)n + B_t,
B_0=0,   B_(t+1)=3^(w_t) B_t + w_t 2^t .
```
Put α=log_3 2. At the boundary the first-drop time is the first t with s_t<αt. This defines a **continuous** extension to X of the integer first-drop time into the one-point compactification of the positive times (∞ means no drop). For any finite horizon, the cylinder fixes the affine data. Along it the sign of T^t(n)−n eventually equals the sign of 3^(s_t)−2^t, which never vanishes for t>0; take the maximum of the finitely many thresholds. This is precisely continuity of the finite-horizon reads, including at infinite first-drop time. For first contracting prefix t a positive representative drops there iff n > B_t/(2^t−3^(s_t)). The identity B_t/3^(s_t)=Σ_(i<t:w_i=1) 2^i/3^(s_(i+1)) gives B_t/3^(s_t)≤s_t/3 at that first hit because all earlier prefixes have nonnegative slope drift.

### Exact checks for the three pairs

| n | First shortcut below n | Landing | First contracting prefix |
|--:|--:|--:|--:|
| 3 | 4 | 2 | 4 |
| 4 | 1 | 2 | 1 |
| 10 | 1 | 5 | 1 |
| 11 | 5 | 10 | 5 |
| 31 | 56 | 23 | 56 |
| 32 | 1 | 16 | 1 |

The odd members' first contracting words have (t,s_t)=(4,2),(5,3),(56,35). The least *integer height* satisfying the drop inequality on these affine branches is respectively 1,5,5; it need not belong to the branch. Thus every positive representative of the actual three residue classes has the displayed first-drop time. The even members all share the same single-bit 0 cylinder. In particular 31/32 is not a claim about all seeds modulo 32: the exact branch for the first-drop time of 31 here is modulo 2^56.

## 2. Size of the obstruction at the end

Let K be the boundary set with no contracting prefix, and let C_t count its length-t prefixes. Every word obeying s_j≥αj for each j≤t extends by all ones and therefore really is a prefix of K. For each fixed t, C_t/2^t is also the natural density of positive integers not yet dropping at time t: a word with a contracting prefix contributes finitely many exceptions, and a word without one contributes its entire residue class.

Write k=ceil(αt). A word with k ones has positive total drift. Rotate after an index of minimum cumulative drift to obtain a nonnegative prefix path (on the wrap, the total drift adds a positive constant). Each cyclic word orbit has at most t elements. Consequently
```
(1/t) binom(t,k) ≤ C_t ≤ Σ_(j≥k) binom(t,j).
```
The upper sum is within a bounded factor of its leading term because α>1/2. In the parity metric (distance 2^(-first differing index)), this implies that the Hausdorff dimension is **H₂(α)=0.949955527188...**: the upper bound uses the cylinder cover. For the lower bound concatenate arbitrary good blocks of a fixed length L with exactly ceil(αL) ones. Nonnegative drift at each block prefix and end places every concatenation in K. The equal-weight product measure on these blocks gives dimension log₂(#blocks)/L by the cylinder bound, which tends to H₂(α) by the rotation lower bound. This is a boundary dimension, not a lower bound on the size of the set of positive integer counterexamples.

Integer-only replay: start a[0,0]=1 and set a[t,j]=a[t−1,j]+a[t−1,j−1] when 3^j≥2^t, otherwise 0 (out-of-range entries 0). Summing a[t,j] gives C_t. At t=3,4,10,11 the values are 2,3,64,128. At t=31,32 they are 23,642,078 and 41,347,483. For the pair checks, iterate the recurrence in §1 with exact integers and compare 3^s and 2^t before the first drop; the 31 output at time 55 is 46 and at time 56 is 23.

## 3. Tournament and smoothing consequences

For a boundary tape order the labelled times 0,...,t by s_i−αi. There are no ties, so **every resulting tournament is transitive**. But the rank of the *marked* time zero distinguishes survival through t from first crossing (it is the minimum exactly when there is no crossing). To push this to the intransitive end, in the prior Hamilton spine s,X,v,Y,z with closing arc z→s, use the cross-arc x_i→y_j iff the height at j is at least the height at i (using the drift at the boundary). A marked triple x_i,v,y_j is transitive exactly for that bit; otherwise it is cyclic. The spine and closing arc are fixed and make the whole board strong for all bits. Thus its reachability topology is indiscrete while the marked triangles retain the entire first-crossing register. Keeping just the unlabeled transitive order in the first chart, or just the indiscrete reachability in the second, loses the same mark.

A continuous real function on the *parity space alone* satisfying V(Tn)≤V(n) for positive n extends the inequality by density to the full shift. On a periodic point the inequality must be equality at each step. Periodic points are dense, so V is invariant everywhere; a dense orbit (concatenate all finite words) then makes V constant. Changing a smooth structure on an ambient space cannot evade this if the proposed certificate restricts to a continuous function of parity alone.

On X the obstruction gives a precise specification for a possible geometric proof: it suffices to construct a continuous V equal to 1 on the whole boundary, strictly below 1 on the integer interior, and strictly decreasing at every positive integer off {1,2}. A non-hitting orbit would either repeat (contradicting strict decrease) or tend to infinity in ordinary height, where continuity and compactness give V→1, again a contradiction. Conversely if Collatz holds, let M(n) be the maximum shortcut orbit height and τ(n) the time to {1,2}. One may use
```
V(n)=1−1/(M(n)+1) + (1/(M(n)+1)−1/(M(n)+2))(1−2^(−τ(n))).
```
The M-bands are ordered and disjoint, τ drops if M stays fixed, and M(n)≥n gives continuity across the boundary. This equivalence does not manufacture the desired V without Collatz. A possible independent route would construct a marked height-sensitive certificate with this boundary condition from geometric data, rather than smooth a parity-only model or treat the existence of a smoothing as a descent theorem.

An [independent calculation of the cylinder residual](https://github.com/eliottcassidy2000/math/blob/381096e60b5b80a1a1f5cd78e31ed29d7a30a3f0/research/collatz-certified-cylinder-residual-exact-dimension.md) obtains the same dimension and adds vanishing Hausdorff measure at the critical dimension.
