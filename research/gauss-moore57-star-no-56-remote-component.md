# One remote 56-component cannot support a Moore-57 star eigenfunction

Extend the [50-site sign and remote branch code](https://github.com/eliottcassidy2000/math/blob/819faaffb86024218c2dcea9908176d7304474e0/research/ramanujan_moore57_minimal_sign_support_star_remote_components.md). In a hypothetical degree-57 Moore graph, for any 49-leaf positive star, the eight remaining depth-two branches have at most **four** connected components, each with at least **112** sites. A +7 eigenfunction with that positive star has negative support at least 112 and total support at least **162**, improving the prior 106 lower floor for the star case. This does not affect the separate two–Hoffman–Singleton case and is not a nonexistence proof.

## Remove one possible component size by exact two-step saturation

The prior remote-code argument shows that component size is a multiple of 56. Every chosen-side depth-two vertex has exactly n/56 neighbors in a given n-site remote component. Suppose n=56. There are seven sites in each of its eight branch fibers, and each chosen-side external site has **exactly one** neighbor in the component. The only external vertex that can be the common neighbor of two component sites is their shared branch head, if they lie in the same fiber: other remote components contribute no edges, the root has no remote contact, and each chosen-side depth-two vertex has just one contact.

Consequently every cross-fiber pair is joined either directly or by a unique two-step route entirely in the component, and same-fiber pairs have no such internal route. Write H for its adjacency and D for the block matrix of the eight seven-by-seven all-ones matrices. Accounting for the seven returns on the diagonal gives
```
H²+H=7I+J−D.
```
The quotient on branch-constant vectors is K8, with trace zero. On the complementary 48-dimensional rational space with each branch sum zero, J and D vanish, so H satisfies x²+x−7=0. This irreducible quadratic forces 24 copies of each conjugate and trace −24. The total trace must be zero. Contradiction.

Thus all components have weights k≥2 measured in units of 56, summing to 8. An allowable negative support is a nonempty union of components, so its size is among 112,168,224,280,336,448. These are necessary possibilities, not existence assertions; in particular 392 is also excluded because its complement would have weight 1. There are at most 15 nonempty support choices for any fixed star.

## General marked version and the small Moore control

For the analogous star in degree d²+d+1, the residual block consists of d+1 branches, each of size d(d+1), with components of sizes divisible by d(d+1). The proof above for a component using one such unit gives a zero-sum contrast of dimension d²−1 with quadratic x²+x−d; its branch-constant quotient is K_(d+1). For d≥2, a nonsquare discriminant is impossible by trace. For a square discriminant 4d+1=(2r+1)², vanishing trace requires 2r+1 to divide d²−1 (since it is coprime to r+1). But 16(d²−1)≡−15 mod 2r+1. Therefore the one-unit component requires d∈{2,6,56}. With d=2, the known Hoffman–Singleton six-cycle remote components meet that test and show why replacing the marked overlap by a naked spectrum would lose the transition. At d=7, one external contact per site would give full cross-fiber two-step saturation, and that saturation is what contradicts trace. The next regime (two external contacts per site) allows a genuine additional pair register rather than the scalar saturation equation.
