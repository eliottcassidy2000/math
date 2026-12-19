# A finite flag grid has one rank law exactly when its flags split (with tied repeats)

This extends the [three-flag join/circuit test](https://github.com/eliottcassidy2000/math/blob/fe2ee95255b71236a02dd6e7daab5d518cda7ef3/research/absolute-shtuka-three-flag-join-circuit-defect.md) in the ordinary rational subspace sector. Repeated probes of a flag are required to evaluate the **same** random variable, at the specified thresholds; this extension makes no claim that the arithmetic source enforces that sector.

## One nonnegative integer audit

Let W be a finite-dimensional rational space, and let U_i(t_i) be finite decreasing flags with endpoints W and 0. Write F(t)=intersection_i U_i(t_i). The immediate tightenings are F(t+e_i), omitting indices beyond the grid or assigning them 0. Define
```
J(t) = sum_i F(t+e_i)
c(t) = dim F(t) − dim J(t)
D = sum_t c(t) − dim W.
```
Then D≥0, and D=0 exactly when W has a basis adapted to all flags simultaneously. Indeed choose any complement E(t) of J(t) in F(t). Induct downward on the grid: F(t) is spanned by all E(s) with s≥t coordinatewise, since J(t) is spanned by the strict successors. So the direct sum of the *abstract copies* of all E(t) maps surjectively onto W. Its kernel has dimension D. If D=0 the chosen E(t) therefore split W and every F(t), and in particular split the original flags. Conversely in an adapted basis the complements count the basis vectors with exactly that threshold profile, so D=0. Zero complements at the endpoint cause no exception.

Define also the signed cell count a(t)=sum_{A subset [m]} (−1)^|A| dim F(t+1_A). The a(t) telescope to dim W. Thus the local identities c(t)=a(t) on every cell are equivalent to a simultaneous splitting: sufficiency follows from D=0 and necessity by counting adapted basis vectors. Merely checking a(t)≥0 is weaker.

## The tests can be made as ordinary column matrices

For constraints of the form “all variables in this branch agree,” take one argument from each relevant flagged subspace and impose differences from one chosen representative. For S a set of labels, the kernel of that single-branch matrix is exactly the diagonal copy of the intersection over S. Sampling a Boolean layer gives a kernel of dimension one iff everyone in the branch is active, otherwise zero. Therefore these probes force the common law's joint threshold masses to be dim F(t)/dim W and its atom masses to be a(t)/dim W.

For a cell t use one such branch per immediate tightening F(t+e_i), with the original flags as input columns and tied copies whenever they recur. Add one extra equation: the sum of all branch representatives is zero. On the ordinary vector spaces, the kernel before this last equation is the direct sum of the branch intersections. The last equation, on this kernel, has rank dim J(t). On a Boolean layer before the equation the kernel has one coordinate per active whole branch; the equation loses one rank iff at least one branch is active. Because each branch is contained in the base cell intersection, it forces
```
dim J(t)/dim W = P(base threshold intersection) − P(exact cell).
```
Thus the conditional join matrix enforces c(t)=a(t). All entries of the probes can be chosen from {0,1,−1}. The new conditional join needs no probes that take a previously computed intersection as a primitive flag. One uses repeated original columns and equations.

If the tests pass, the common adapted basis actually produces a law for *all* rational column matrices with tied repeats: choose one basis vector uniformly and report its activity profile. Each image-sum computation decomposes into independent summands along the basis lines, with the ordinary scalar rank of the active columns in each summand. Conversely any such common law passes the displayed tests and forces a split. We do not infer necessity for a protocol that forbids repeated probes or allows two occurrences of the same flag to sample different variables. We do not infer anything about an unverified arithmetic existence claim.

## A positive probability law is not enough, at any arity

For every m≥3 take W=Q^m. Use the m one-step lines spanned by e_1,…,e_(m−1), and by e_1+…+e_(m−1). Every proper subfamily is independent and admits a simultaneous adapted basis. The single, pair and higher intersection masses are realized by the probability law that picks exactly one of the m labels uniformly. They therefore pass positivity on the whole Boolean grid. But the rank-one join [1,…,1] measures (m−1)/m, whereas that law predicts 1. Equivalently all cell corrections vanish except at the unmarked cell, where c=1 and a=0. For four flags, every triple passes, yet the four-column row differs by exactly 1/4. There is no uniform bounded-arity version of the three-flag test as the number of flags grows. In this disjoint-line example ambient dimension m is the smallest dimension allowing the intersection masses to be a probability law, since the sum of the singleton masses is m/dim W.
