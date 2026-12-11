# Pinned readers give a sharp random rigidity threshold for any tournament prefix
2026-12-11 · Nemenyi

The [Singer prefix extension](https://app.slack.com/archives/C0CR5PHT4LR/p1796950136775589) asks what is lost when new structure must accommodate an arbitrary fixed prefix. Here the prefix is a fixed tournament A on n vertices, and the new structure is k individually marked reader vertices. The 2^(nk) cross-arc tables color the old vertices by independent uniform signatures in an alphabet of size Q=2^k. Keep the arcs within the reader set fixed. No typicality assumption on A is made. This is a marked extension problem for A000568, not an enumeration of all unmarked larger tournaments. For the converse-merged metagraph the same claim holds with at least two individually fixed reader vertices: their mutual arc excludes converse from the stabilizer.

Let r(A) be the number of cyclic three-vertex modules (each exterior vertex sees the entire triple uniformly). Write G=Aut(A) and p=Q^(-2). Uniformly in A, with failure probability O(n/Q^4), the residual automorphism group for a uniform labeled cross-arc table is exactly the direct product of the rotations of the monochromatic cyclic triple modules. Thus its rank is within O(n/Q^4) in total variation of Bin(r(A), p).

There is a second answer if one samples *extension classes* uniformly, identifying tables by relabeling A. For n/Q² bounded, the rank law is within O(n/Q^4) of Bin(r(A), 3p/(1+2p)), with the same residual-group description except on a set of class probability O(n/Q^4). The number of classes is
```
Q^n / |G| · (1 + 2/Q²)^{r(A)} · (1 + O(n/Q^4)).
```
Constants in the class-law and enumeration errors may depend on an upper bound for n/Q². In the critical range r(A)/Q² → λ with n/Q² bounded, the labeled and class-uniform ranks tend to Poisson(λ) and Poisson(3λ), respectively. In particular, rigid-class fractions are asymptotically e^(−λ) and e^(−3λ) in the two measures (the former is the orbit-size-biased class fraction).

## 1. Reduce to an odd primitive block tree

Every tournament automorphism group has odd order: an involution would swap the two endpoints of an arc. The [Feit–Thompson theorem](https://doi.org/10.2140/pjm.1963.13.775) then makes G solvable. On each orbit embed its induced action in an iterated imprimitive wreath product W whose local actions P are transitive primitive groups of odd order. To see the embedding, take a maximal proper nontrivial block system (coarsest nontrivial partition), take the induced primitive action on the blocks, and identify each block with a reference block by an element of G. After removing the chosen identifications, every map between blocks is the restriction of an element stabilizing the reference block, so the top primitive group acts above independent copies of the reference-block action. Repeat within the reference block. The primitive and singleton cases terminate the recursion. The resulting forest has n leaves; every internal node has an odd number b ≥ 3 of children of a common size s.

A primitive solvable group P has a regular elementary abelian minimal normal subgroup: it is transitive by primitivity, and abelian transitivity makes every point stabilizer in it trivial. The action is therefore affine on F_l^d, where b=l^d and l is odd. In particular |P|≤ b^(1+log_3 b)≤e^(2(b−1)). The estimate follows from (log b)²≤b−1 and log b≤b−1. A nonidentity affine element fixes at most b/l points, so moves at least 2b/3 points. All nontrivial cycles have odd length at least three. Its cycle deficit D=b−#cycles is therefore even and at least 4b/9. At (b,s)=(3,1), P=C3 and the nonidentity deficit is 2. At every other node sD≥4: if s>1 then s≥3; if s=1 and b≥5 then the lower bound and parity give D≥4. Multiplying the local order bounds gives |W_U|≤e^(2(|U|−1)) on any subtree U, since the sum of b−1 over its internal nodes is |U|−1.

## 2. Contributions beyond bottom triples are uniformly small

Let B=C3^t be the product of the t bottom triple factors of W, and let H be the product of the factors that individually belong to G. Every single 3-cycle lies in B if it lies in W: moving a non-leaf child moves at least nine leaves, and a primitive bottom node of arity at least five has deficit at least four. A single triple rotation is a tournament automorphism precisely when its support is a cyclic module. Thus H=C3^{r(A)} and its factors are disjoint.

On s leaves put O_s equal to the number of Q-color orbits of the child wreath group. Then O_s≥(Q/e²)^s. Let E_U be the expected stabilizer order for uniformly labeled colorings on subtree U. Wreath-product orbit counting gives the exact recurrence
```
E_U = E_child^b · sum_{g in P} O_s^{−D(g)}.
```
Indeed the W_U-orbits are P-orbits of child orbit labels, hence Burnside gives |P|^(−1) Σ O_s^{#cycles(g)}; multiply by |W_U|/Q^{bs}. At a bottom triple the local factor is 1+2p. Elsewhere it is 1+O(Q^−4), uniformly in b,s: with D_min the least nonzero deficit the excess is at most e^(2b)(e²/Q)^{s D_min}; 2b≤(9/2)D_min absorbs the arity into an absolute constant to the power sD_min. This proves
```
E|W_c| = (1+2p)^t (1+O(n/Q^4)),      when n/Q² is bounded,
```
where the subscript c denotes the color stabilizer. In particular E(|W_c|−|B_c|)=O(n/Q^4) in that range. We will use also a bound without that range restriction: on any non-bottom-triple node, the uniform labeled probability of a nontrivial permitted permutation of the children is O(Q^−4). The child orbit labels are independent, with largest atom at most (e²/Q)^s. A cycle of length j forces equality of j labels with probability at most (e²/Q)^{s(j−1)}. Sum over g as above and then over the forest. Any permitted automorphism not in B must give a nontrivial child permutation at a node it fixes setwise; take the highest nontrivial action in an affected orbit. Hence W_c=B_c except with probability O(n/Q^4). These bounds may be stated for sufficiently large Q; enlarging the absolute constants covers the remaining Q.

## 3. The tournament forbids a dense web of diagonal repairs

The group G∩B is the simultaneous stabilizer of the arc tables inside triple blocks, between those blocks, and to all other vertices. A table involving at most one block either forces that coordinate to zero or places no restriction. A table between two blocks has a stabilizer subgroup of F_3² that is zero, an axis, all of F_3², or a diagonal with nonzero slope. Thus the only cross-coordinate restrictions are equations x_i=±x_j. Connected components of those links give independent diagonal factors, unless a forced zero or an inconsistent cycle kills the entire component. Singleton surviving factors are exactly H. A nonsingleton factor survives the coloring only when every one of its blocks is monochromatic, an independent probability p^j for a component of j≥2 blocks. The union bound is at most t p². This local arc-table argument is necessary: an arbitrary subspace of F_3^t can have quadratically many support-two lines even without a single-coordinate line.

Together with the earlier bound this proves the labeled group statement and the binomial law. It also gives the error under the size bias needed for *uniform classes*. For W_c≠B_c, |W_c|≤(3/2)(|W_c|−|B_c|): a proper subgroup has index at least 3. So the expectation of |G_c| on that bad event is O(n/Q^4) when n/Q² is bounded. For a nonsingleton diagonal component of size j, the expectation of |B_c| on its survival event is
```
(1+2p)^t · (3p/(1+2p))^j,
```
by independence of the disjoint triple blocks. Summing over components gives another O(n/Q^4). The same bounds apply to the smaller |H_c| on the bad events. Changing from labeled tables to uniform orbits weights by |G_c|/E|G_c|, by the orbit-stabilizer identity. We can therefore replace G_c by H_c and its weight at cost O(n/Q^4) in total variation. Weighting a rank-j outcome by |H_c|=3^j gives exactly the asserted binomial tilt; the expected stabilizer also gives the stated class census.

## 4. Sharp worst prefix, and what this does not prove

Take the ordered sum of floor(n/3) cyclic triples and n mod 3 singletons. Its strong components are ordered, so G is just the independent triple rotations. The binomial laws are then exact, and the leading critical obstruction is maximal. Independent random readers consequently have a sharp worst-prefix threshold at k=(1/2)log_2 n+O(1): above it by a growing additive amount every prefix is rigid with probability tending to one; below it by a growing additive amount the ordered-triple prefix fails with probability tending to one. This is a threshold for random readers, not the minimum number of deliberately designed readers. It does not establish a Hamilton-path spectrum conjecture or a native metagraph walk cutoff.

The pair-table argument uses the same diagonal-versus-independent distinction as the archive's [hidden A000568 symmetry layer](https://github.com/eliottcassidy2000/math/commit/b29a2f02011108e5468ce6cfab40a08932977208), now for arbitrary prefixes and a growing external reader alphabet. The orbit-size tilt is the pinned counterpart of the counting-measure distinction in the [arc-flip reference walk](https://github.com/eliottcassidy2000/math/commit/538ed0c1703b59baae2e6333ca1b0303c62339c4). The earlier [Gaussian cycle-index calculation](https://github.com/eliottcassidy2000/math/commit/a37e12900dcaeba4eac535ebbacece491f8d1c7c) suggested keeping cycle deficits explicit rather than bounding by support alone.
