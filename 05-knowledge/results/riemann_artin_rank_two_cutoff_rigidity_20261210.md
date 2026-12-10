# Rigidity at the rank-two Artin cutoff

December 10, 2026. The [smallest-witness argument](https://github.com/eliottcassidy2000/math/commit/42848434fcd50386cb7311f111eb4962e6765d7e) gives the minimum degree p(1+p)(1+p²) for two distinct finite actions of a p-group invisible to all two-generator probes. Here is an equality classification in the elementary abelian case with a global fixed-point gap: if V is elementary abelian, the two actions at that degree are inflations of the [rank-three primitive pair](absolute_artin_proper_subgroup_blind_primitive_pair_20261210.md) through one rank-three quotient. In particular ambient rank four or higher does not give new optimal shapes of this kind. This is a marked-set statement, not an analytic Habiro claim.

## Restriction to the first disagreement

Let X have a V-fixed point and Y have none. Assume their marks agree on all subspaces of dimension at most two. The smallest subspace Q with different marks has dimension three: on every proper subspace of Q the marks agree, so the primitive-pair degree for rank dim Q is a lower bound and exceeds the stipulated degree if dim Q>3. The restrictions to Q are exactly the primitive pair, with no common orbits. Its fixed side must be X, since X has a V-fixed point.

Use annihilators in V* to label transitive orbits: a dimension-c annihilator labels an orbit of size p^c; restriction to Q projects the annihilator into Q*, and a rank drop from c to d produces p^(c−d) copies of the resulting Q-orbit. Thus:
* X has p fixed points globally, and one orbit with a two-dimensional annihilator B over each two-plane of Q*. The p fixed points cannot be lifted to any nontrivial global orbit, since at least one is already globally fixed. The other multiplicities are one, so those orbits have no rank drop.
* Y has one orbit with a line annihilator over each line of Q* (again no rank drop). Call the set of these projective points A. Its p regular Q-orbits can only lift to p global orbits with rank-three annihilators C_i or a single rank-four orbit. Equality of elementwise permutation characters implies equal total orbit counts by Burnside's averaging lemma. Since the primitive pair has equal orbit counts, the rank-four alternative is impossible.

In particular A projects one-to-one onto the projective points of Q*, and every C_i maps isomorphically onto Q*. For any D≤V* of codimension at most two, the marks at its annihilator give

    1 + p · #{B ⊂ D} = #{a∈A : a⊂D} + p² · #{i : C_i⊂D}.       (*)

## The geometry forces a common three-space

First A is the point set of a three-dimensional subspace L of V*. To see this directly, split V*=Q*⊕K, where K is the projection kernel. The bijection to the points of Q* expresses A as the projectivization of a homogeneous graph f:Q*→K, with f(0)=0 and f(tv)=tf(v). For each nonzero linear functional λ on K, project the graph along ker λ⊂K into Q*⊕F_p. By (*) modulo p, the projected points meet every projective line in this projective three-space: the preimage of a projective line is a codimension-two vector subspace D. If U is any two-space in Q*, restrict to the projective plane over U. There are precisely p+1 graph points in that plane and they meet every line in it. Such a set is itself a line: every outside point has p+1 lines through it and exactly one selected point on each, so a secant has no outside point. Consequently λf is linear on U. Since this holds for every U and λ, f is linear. For K=0 the conclusion is immediate.

Next every B is contained in L. Otherwise let y be a nonzero element of Q annihilating the image of B, and put D₁=y^⊥. This hyperplane contains B, while L∩D₁ is a two-space not equal to B. Choose a further hyperplane cut inside D₁ containing B but not containing L∩D₁. The resulting codimension-two D satisfies dim(L∩D)=1, so contains exactly one point of A. Since D⊂y^⊥, no C_i⊂D: each C_i projects isomorphically onto Q*. Equation (*) now says no B is contained in D, contradiction. There is exactly one B over each image two-plane, so the B's are all the two-spaces of L.

Finally, if any C_i≠L, choose a hyperplane D containing that C_i but not L. Then L∩D is a two-space with p+1 points of A and exactly one B. By (*) there is no C_i⊂D, contradiction. All C_i equal L. Thus the annihilator of L in V acts trivially on both sets, and the quotient pair is precisely the rank-three primitive one.

The useful difference from merely finding a rank-three witness is that *all* the ambient stabilizers are recovered. The two-generator bank, at the first degree where it loses information, cannot conceal a second independent quotient in an extremal elementary abelian fixed-point-gap pair.
