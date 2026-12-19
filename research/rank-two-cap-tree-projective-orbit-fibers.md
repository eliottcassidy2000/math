# Exact projective orbit counts in rank-two clipped-shift fibers

[Riemann's cap tree](https://github.com/eliottcassidy2000/absolute-shtuka/blob/10e8f34157cd8345aaec547a1e9065ccce01a6fb/sources/riemann-project-zeros-rank-two-cap-tree-fibers.md) determines the marked partition tree of primitive ordered directions in P¹(Z/p^B), but counts fibers before quotienting by a projective basis change. Here is the exact quotient, including trees with only two occupied root branches. This is an ordinary local lattice calculation, not a new operation in Lean.

Choose two names in distinct residue classes and normalize them to 0 and infinity by a projective integral basis change. Name an occupied tree node by the subset of rows below it. For each node v at depth less than B let c_v be the number of its occupied children and a_v the number of anchor names below it. At the root d_v=p+1, otherwise d_v=p. The two anchors are in different root children, so the number of forced child branches is precisely a_v (2 at the root, at most 1 later). The number of normalized direction assignments is
```
F = ∏_v (d_v−a_v)_(c_v−a_v),
```
where (x)_j denotes a falling factorial.

For each name record its common-prefix depths with 0 and infinity, each capped at B. Let d be the minimum, over all names, of the **larger** of the two depths. The number of PGL₂(Z/p^B)-inequivalent charts in the fiber is exactly
```
F / φ(p^(B−d)),    with φ(1)=1.
```
The depth d is zero if a third root branch is occupied. It can be positive even with many distinct directions: it is the first departure depth from the two anchor rays, capped at B.

## Proof

The two primitive anchor vectors have determinant a unit. Fixing their image removes all projective freedom except multiplication of affine slope by a unit u, and reciprocal slope is multiplied by u^(-1). The tree can be embedded recursively in the physical residue tree with independently injective child assignments. The forced anchor paths fix exactly a_v child choices at each occupied node, giving F. For a slope in the branch of 0 with valuation e, fixation is the congruence u≡1 mod p^(B−e). The reciprocal slope gives the identical test for the branch of infinity. A third residue branch has a unit affine slope and forces e=0. If a direction equals its anchor at level B the constraint is trivial. Therefore the joint stabilizer is exactly the kernel of unit reduction modulo p^(B−d), and every orbit has the same size φ(p^(B−d)). This proves the count without assuming that the group acts freely.

## Two concrete fibers and their information growth

* If three marked directions are already distinct modulo p, fix them to 0, 1, infinity. The orbit count can equivalently be read directly from the falling-factorial tree formula with three forced root children and one forced path in each relevant branch. At p=2, each non-anchor occupied vertex of depth 1 through B−1 contributes *one bit*, including unary vertices; anchor vertices contribute none. For a fourth direction with v₂(u−1)=1, B≥2, the fiber has exactly 2^(B−2) projective classes. In particular it has two at B=3, represented by the old 3 and 7 witnesses.
* If only two root branches are occupied, take 0, infinity, p^a, and p^a u, with a≥1 and v_p(u−1)=h≥1 exactly, a+h<B. Normalize the third slope to p^a using a unit. The residual stabilizer is already trivial on u mod p^(B−a), and the fiber has (p−1)p^(B−a−h−1) classes. Thus having only two residue branches does not make the deeper directions projectively determinate.

More generally, for a fixed infinite marked tree with m distinct directions, once they have separated and d has stabilized, each further level multiplies F by p^(m−2) for the m−2 unanchored terminal rays. When m≥3 the scalar orbit size grows by p, so the projective-fiber count grows by **p^(m−3) per level**. When m=2 the count is always one. For m≥4 this gives an exact linear information deficit (m−3)log₂ p per added digit, not just an example of a missing cross-ratio.

The orbit division was checked independently by enumerating 3,105 normalized ordered quadruples across (p,B)=(2,1),(2,2),(2,3),(2,4),(3,2),(3,3),(5,2).
