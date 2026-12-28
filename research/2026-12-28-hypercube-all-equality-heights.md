# All optimal unit-edge heights on the hypercube

The [separable-optimum theorem](https://github.com/eliottcassidy2000/each-problem/commit/1cf6c1aa730132fcec29111da6225a0355bfbd12) shows that the maximum median spread on the d-cube is S_d=d binom(d−1,floor((d−1)/2)). Here is a complete classification of ALL equality heights on Q_d, not merely one extremizer.

Write cube coordinates as independent signs s_i∈{−1,1}, and let H be an integer function changing by exactly one on each edge. Up to adding a constant, every equality height is:
* for **odd d**, precisely H=(1/2)Σ_i ε_i s_i, ε_i∈{−1,1};
* for **even d**, either the same linear form, OR one folded pair
      H=(1/2)(ε s_i s_j + Σ_(k≠i,j) ε_k s_k),
  with i≠j and all signs ±1.

A translation makes these heights integer if the centered form is half-integral. Thus at d even there is an additional nonseparable optimal family: a parity/XOR fold of just one pair of coordinates, never two. With H at the all-plus vertex fixed to zero the exact number of optimal heights is 2^d for odd d and 2^d+binom(d,2)2^(d−1) for even d. The folded family has Hamming-(d−1) height multiset with every multiplicity doubled. The distinction between odd and even is essential.

## Proof by sharp martingale convexity

Let f=H−EH. Reveal the coordinates in any chosen order and let M_k=E[f|first k signs], so M_0=0 and M_d=f. Conditional on the previously revealed signs, the next increment is two opposite numbers ±a with |a|≤1/2: changing the next bit changes H by ±1 for every choice of other signs, so the difference of the conditional averages is at most one.

Define V_j(z)=E|z+(1/2)(ξ_1+...+ξ_j)|, with independent fair signs ξ. For any convex V, [V(z+a)+V(z−a)]/2 is nondecreasing for a≥0. Hence E[V_(d−k)(M_k)] is nonincreasing in k, and
    (1/2^d) sum_v |H(v)−median(H)| ≤ E|f| ≤ V_d(0)=S_d/2^d.
The first inequality holds since a median minimizes total absolute deviation. The Hamming height attains both; the formula for S_d follows from the binomial telescoping identity. If H optimizes, all inequalities are equalities, including the martingale inequalities for EVERY coordinate ordering.

### Odd d

Reveal coordinate i first. The first conditional average is M_1=a_i s_i, where a_i=E[f s_i], |a_i|≤1/2. Since d−1 is even, the fair sum of d−1 half-signs is an integer and has a positive atom at zero; V_(d−1)(z)=V_(d−1)(0)+p_0|z| for |z|≤1/2. Equality in the first step therefore forces |a_i|=1/2. The discrete derivative D_i H=(H(s_i=1)−H(s_i=−1))/2 takes only ±1/2; its average is a_i. Saturation means the derivative has the SAME sign at every vertex. Each coordinate can be revealed first, hence all derivatives are constant, giving the linear form.

### Even d

For any pair i,j reveal those two coordinates first. Write the conditional centered average in its literal Walsh basis:
    M_2=a_i s_i+a_j s_j+b_ij s_i s_j,
    b_ij=E[f s_i s_j].
Its edge differences have magnitude ≤1, so |a_i|+|b_ij|≤1/2 and |a_j|+|b_ij|≤1/2. Also |M_2|≤1. Now d−2 is even; V_(d−2)(z)=V_(d−2)(0)+p_0|z| for |z|≤1, with p_0>0. (For d=2 this is V_0=|z|.) Equality at step two gives E|M_2|=1/2.

For arbitrary real a,b,c, the average of |a s+b t+c st| over two signs is
    max(|a|,|b|,|c|,(|a|+|b|+|c|)/2).
This follows by pairing every sign triple with its negative to reduce to the eight independent sign triples, then ordering the three magnitudes. Under the two Lipschitz bounds, equality to 1/2 is possible only if either |a_i|=1/2, |a_j|=1/2, or |b_ij|=1/2. Indeed if c≠0 the half-sum is at most 1/2−|c|/2, and if c=0 equality of the half-sum itself requires both |a_i| and |a_j| to be 1/2.

Call a coordinate linear if |a_i|=1/2; as above it has constant derivative. If two coordinates i,j are not linear, the pair test forces |b_ij|=1/2, and a_i=a_j=0. Moreover b_ij=E[D_i H · s_j]=E[D_j H · s_i] and each integrand is ±1/2. So saturation forces D_i H=b_ij s_j and D_j H=b_ij s_i at ALL vertices. Thus H=b_ij s_i s_j+H_rest(s_(others)) plus a constant, and every b_ik or b_jk for k outside this pair is zero. A third nonlinear coordinate would contradict the same pair test with i. Exactly one nonlinear coordinate is also impossible, because after subtracting the constant linear derivatives on all other coordinates, the remaining one-coordinate function changes by exactly one across its only edge. Hence there are either none or exactly one parity-folded pair, as claimed.

Finally both extremizer types attain equality: the linear height is a translated signed Hamming weight (all distributions coincide), and for a folded pair the product sign is fair and independent of every other sign. The folded height distribution is that of d−1 independent half-signs, repeated twice. For d even, the average absolute Rademacher sum is unchanged from d−1 to d, equivalently S_d=2 S_(d−1), because the preceding odd-length sum never vanishes and adding a fair half-step does not change its expected absolute value. The median is the symmetry center. Count the distinct Walsh supports and signs; fixing an anchor removes exactly the additive freedom, giving the stated formula.

## Exact controls

Depth-first enumerate cube vertices in increasing Hamming weight, anchored at zero. For each vertex its already assigned lower neighbors constrain its allowed heights to the intersection of their two-point ±1 neighborhoods. At full assignment evaluate sum largest half minus sum smallest half. Counts:
|d|anchored integer heights|optima|spread|
|--:|--:|--:|--:|
|1|2|2|1|
|2|6|6|2|
|3|38|8|6|
|4|990|64|12|
|5|395094|32|30|
All optimal distributions agree with the classified forms.

## Connections

This sharpens the [cube product theorem](https://github.com/eliottcassidy2000/each-problem/commit/1cf6c1aa730132fcec29111da6225a0355bfbd12) and [balanced graph-transport rare-noise exponent](https://github.com/eliottcassidy2000/each-problem/commit/9d0a3e9826021d4ff9d7540cc26336cd9b30c707). The literal pair Walsh coefficient is a named read, connected to [valuation transport](https://github.com/eliottcassidy2000/math/commit/a56423a172120e61b991dac55f17519627485910) and [all-degree symmetric cube distance](https://github.com/eliottcassidy2000/math/commit/e348e05b9bb5dcff695aaef9a95242924ce1324d). In even dimension exactly one XOR fold is invisible to the median spread, in odd dimension none is. The rare-noise prefactor may still distinguish the two even-dimensional families; the exponent alone does not. No classification on arbitrary bipartite products or unrestricted tournament conjecture is claimed.
