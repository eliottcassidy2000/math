# Rank-two repair layers: saturation is a subgroup, and unsaturated planes coincide

Let p be odd and let W_i⊂M₂(F_p), indexed by i∈Z/e, be stabilized layers satisfying [W_i,W_j]⊂W_(i+j), as in the curved-model repair filtration. Put S=sl₂(F_p) and let U_i be the trace-free projection of W_i along the scalar line. The existing [single-layer propagation laws](https://github.com/eliottcassidy2000/math/commit/aabc4ae131228d72ce71abb93e15ae36e195ffcd) distinguish three-dimensional layers. There is also a global compatibility law:

1. **Saturated case.** If any layer contains S, the indices supporting a noncentral direction form a subgroup H of Z/e. Every one of these layers contains S in full. The dimension profile is exactly 3·1_H plus a binary scalar indicator.
2. **Unsaturated case.** If no layer contains S, every two-dimensional projected layer U_i is the *same plane*. In particular different three-dimensional scalar-containing layers cannot be associated with different orthogonal lines. A pair of distinct projected planes is already a certificate that the system is in the saturated case.

These statements apply to the entire period even if the initial saturated grade does not generate the ramification cycle.

## Saturation returns to the original grade

Every nonzero x∈S has a one-dimensional centralizer in S: a nonscalar 2×2 matrix has full matrix centralizer spanned by I and x, and p is odd. Hence [S,x] is two-dimensional. Also the bracket gives an isomorphism ∧²S→S, as seen in the usual basis H,E,F, so [S,U]=S for any two-dimensional subspace U⊂S. It follows that [S,[S,x]]=S.

Suppose S⊂W_g. For any i with U_i nonzero take X∈W_i whose trace-free projection is nonzero x. Commuting twice with S in grade g puts S into W_(i+2g); subsequent brackets preserve the full S in each successive grade i+kg. Choose k≥2 divisible by the order of g to return to i. This forces S⊂W_i even if X was originally only a one-dimensional direction or carried a scalar component.

Now H={i:S⊂W_i} is nonempty and addition-closed, since [S,S]=S. A nonempty addition-closed subset of a finite cyclic group is a subgroup. At such grades the only remaining choice is zero or one scalar direction; off H the above return argument leaves only a possibly scalar direction.

## A pair of planes forces saturation

If U_i,U_j are distinct planes in S, choose a nonzero v in their intersection and extend to bases (v,u) and (v,w). The three wedges v∧w, u∧v, u∧w span ∧²S. Hence [U_i,U_j]=S; scalars in lifts to W_i or W_j do not affect their bracket. Thus W_(i+j) already contains S. In particular a dimension-three scalar-containing layer in either grade is impossible: the saturated case would force it to have dimension four.

## Sharpness of saturated profiles

For pure ramification π^e=p let H be the subgroup of multiples of g, g|e. With K_g=Q_p(π^g), choose any subset J of Z/e. The Q_p-Lie algebra

    K_g · sl₂(Q_p)  ⊕  (⊕_(j∈J) π^j Q_p · I)

has stabilized dimensions 3·1_H+1_J after taking a sufficiently deep exponential subgroup, in the same curved-model construction as the single-layer note. The scalar factors commute with everything; the traceless coefficient field occupies just the residues divisible by g. The decomposition is integral at each layer because 2 is a unit, so no trace cancellation creates extra directions. This realizes every such profile in that explicit model. The proof of necessity is entirely graded and does not assert an absolute-chart comparison.
