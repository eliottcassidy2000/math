# Second-order run census for shortest extinction in C4 × C2^m

Write M=2^m. For the abstract signed-walk shortest extinction words on C4 × C2^m, with a single forbidden point and oriented step symbols, the anchored count is
```
(2M)!²/(2M) · [1 + 1/M + 3/M² + O(M^(−3))].
```
This refines [Gauss's formal run formula](https://app.slack.com/archives/C0CR5PHT4LR/p1797904271678329), using [Lagrange's exact Hamilton-listing criterion](https://github.com/eliottcassidy2000/math/blob/4f7fabcbe0891ddd42e661885ef08574c060eb12/research/lagrange-gilbreath-shortest-extinction-abelian-two-groups.md). It counts abstract group words, not physical prime-gap lifts.

## Exact reduction

The only nonzero possible doubled step is h=(2,0,…,0), taken when crossing the two shores distinguished by parity of the C4 coordinate. Thus at every shore switch the prefix is invariant under translation by h. Each monochromatic run consists of whole h-pairs: subtract the two consecutive invariant switch prefixes, and for the final run use the entire group as the closing invariant set. Within a run any ordering is legal. Each shore has M pairs.

Put w_u=(2u)!/u!, and A_j=[z^M](Σ_(u≥1)w_u z^u)^j, with A_0=0 for M>0. For one shore and j ordered runs, the count is M! A_j: allocate the M named pairs among runs and order their elements. Before anchoring, the first shore is fixed, and relabeling its pairs and their orientations is transitive on the 2M possible first elements. So fixing that first element to zero divides by 2M. The two shores have either the same number of runs, or the first shore has one more. This proves Gauss's exact formula (M!)²/(2M) Σ_(j≥1)(A_j²+A_j A_(j−1)).

## Error calculation

Let a_j=A_j/w_M. One has a_1=1 and
```
a_2 = 2/(2M−1) + 6/[(2M−1)(2M−3)] + O(M^(-3))
    = 1/M + 2/M² + O(M^(-3)).
```
The two terms are the ordered compositions with a part of size one and two respectively. The remaining terms sum to O(M^(-3)): for every u,
```
w_u w_(M−u) / w_M = binom(M,u)/binom(2M,2u) ≤ 1/binom(M,u),
```
by the middle term of Vandermonde, and the sum for 3≤u≤M−3 is O(M^(-3)) (separate u=3,M−3 and bound the middle by M/binom(M,4)).

For completeness, Σ_(j≥2)a_j=O(1/M) and Σ_(j≥3)a_j=O(1/M²). If W_M counts all weighted compositions, its first-part recurrence and Σ_(u=1)^(M−1) 1/binom(M,u)=O(1/M) prove W_M/w_M=O(1) by induction: for all sufficiently large M the multiplier on the preceding uniform bound is ≤1/2. The same recurrence then gives (W_M−w_M)/w_M=O(1/M). For at least three parts the recurrence uses W_(M−u)−w_(M−u) on the remaining mass. The u=1 term is O(M^(-2)); u=M−1 gives zero, and the sum for 2≤u≤M−2 is O(M^(-2)) using the uniform W bound and inverse binomials. This establishes the two tail estimates.

Now Σ_(j≥3) a_j(a_j+a_(j−1))=O(M^(-3)), so the normalized count is 1+a_2+a_2²+O(M^(-3)), as claimed. The 1/M correction comes from a single split shore whose short run has just one h-pair. Two split shores first contribute at order M^(-2).

## Every fixed inverse-power coefficient is finite

Write A(v,j)=[z^v](Σ w_u z^u)^j with A(0,0)=1. For any fixed D and 1≤j≤D+1,
```
A_j/w_M = j Σ_(v=j−1)^D A(v,j−1) · Π_(i=0)^(v−1) [1/(2(2(M−i)−1))]
          + O_D(M^(−D−1)).
```
Indeed the included compositions have a unique large part M−v, giving the j placements and the displayed exact ratio w_(M−v)/w_M. In the remainder, some largest part u is at least M/j but at most M−D−1. Choosing its position and bounding the other composition weights by O(w_(M−u)) gives a sum of inverse binomials over M/j≤u≤M−D−1, which is O_D(M^(−D−1)) for fixed j. This follows by separating v=D+1, then using binom(M,D+2) for the middle; the other endpoint u≥M/j is farther from zero. Also the total normalized weight of compositions with ≥k parts is O_k(M^(1−k)) for each fixed k. Use induction in the first-part recurrence with v=M−u: for u≤M/2 the remaining factor is O_k(M^(2−k)) and the inverse-binomial sum is O(1/M); for u>M/2 the remaining factor is O(1) but v≥k−1, so the inverse-binomial sum is O_k(M^(1−k)). The base k=1 is the uniform weighted composition bound above.

Consequently the exact two-shore expression has an all-orders expansion, in the sense of an asymptotic expansion to every fixed D; there is no assertion of convergence. In particular its normalized factor is
```
1 + M^(-1) + 3 M^(-2) + (47/4) M^(-3) + O(M^(-4)).
```
At third order a_2=M^(-1)+2M^(-2)+7M^(-3)+O(M^(-4)) and a_3=(3/4)M^(-2)+O(M^(-3)); the new terms beyond a_2 are a_2² and a_3a_2. This separates the first two-return run pattern from the next correction within a single split shore.
