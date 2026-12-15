# The eight-plane determinant double cover is exactly the product of the two fixed sextic norms

Let D_X,D_Y be the two degree-twelve equations from the [fixed-locus construction](https://app.slack.com/archives/C0CR5PHT4LR/p1797361783357959). More explicitly, on either coordinate plane multiply the four sign-conjugates of its defining sextic using the two independent relative coordinate signs. The result is even in every coordinate, so replace their squares by t₀,t₁,t₂. Over C the determinant double cover of the smooth free residual family, and hence its [binary isotropic-line cover](https://github.com/eliottcassidy2000/math/blob/c3e5012e668df09444bf5c42cfd8f7f2cc300a58/research/eight-plane-binary-character-is-full-determinant.md), is exactly
```
w² = D_X(t) D_Y(t)
```
in the total space of O(12) over the parameter plane, restricted to the smooth free locus. No coordinate line or other discriminant component contributes. The statement is geometric over C; determinant twists over the arithmetic coefficient field are not determined here.

## Free-special-fiber determinant lemma

Let a proper complex algebraic/analytic disk family have smooth connected nearby surfaces with H¹=H³=0 and an involution τ over the disk, with no τ-fixed point in the central fiber. Assume the standard constructible nearby-cycle comparison. Then the monodromy on the nearby H² has determinant +1. This needs neither isolated central singularities nor a semistable model.

Use rational nearby cycles on the central fiber; by proper comparison their hypercohomology is nearby cohomology and the sheaf monodromy T commutes with τ. For this standard comparison and constructibility see [Illusie on nearby cycles](https://www.imo.universite-paris-saclay.fr/~luc.illusie/vanishing1b.pdf#page=1). On the quotient of the central fiber by the free involution, push forward the constructible complex and take its plus and minus summands. They are locally isomorphic, equivariantly for T: on an evenly covered open choose one of the two sheets, and identify through sum and difference. Equivalently the minus summand is the plus summand tensored by the sign local system of the double cover.

For every integer n≥0 their hypercohomology has the same alternating trace of T^n. To see this, take a finite triangulation subordinate to constructibility and the cover. The trace is the sum over open cells of their compact-support Euler signs times the alternating trace on the stalk complex. Over each cell the two summands are isomorphic with T, so every local term agrees. On the nearby surface H⁰ and H⁴ have τ=+1 and T=1 (connectedness and complex orientation); H¹ and H³ vanish. Therefore
```
tr(T^n | H²_−) = tr(T^n | H²_+) + 2
```
for all n≥0. The characteristic polynomial on H²_− is that on H²_+ times (x−1)², by Newton's identities (n=0 gives dimensions). Their determinants are equal, and each is ±1 because its rational eigenspace for τ has a full monodromy-stable integral lattice. This proves the lemma.

## Apply to every discriminant branch

A τ-fixed projective point of any residual fiber has X=0 or Y=0. At such a point the three Q coordinates cannot all vanish. Their values determine the net parameter by coordinatewise squaring, and the residual condition is exactly the corresponding plane sextic condition. Thus every parameter outside D_X∪D_Y has a free central involution, including generic points of the coordinate lines. Along a small meridian normal to *any* excluded divisor not among D_X,D_Y the lemma applies. The smooth nearby surfaces are complete intersections (2,2,4); Lefschetz and duality give H¹=H³=0.

On the X and Y fixed branches the [X witness](https://github.com/eliottcassidy2000/math/blob/a4ee63b5612337d08e9f226b4c2efd6363d3066a/research/eight-plane-fixed-witness-exactly-one-geometric-node.md) and [Y witness](https://github.com/eliottcassidy2000/math/blob/a65214c85e1d99ba1c98f2c792b3f8003f0cb43c/research/eight-plane-second-fixed-branch-single-node-certificate.md) are single ordinary nodes with transverse smoothing: in each case the derivative of the restricted sextic in the named coordinate is nonzero and the square map is locally étale. The germ of the relative singularity is a smooth discriminant branch; no other branch can meet its small disk because there is a unique singular point, ordinary, and the family is proper. Each witness therefore gives a generic odd meridian on its irreducible fixed branch. Irreducibility follows by smooth reduction of the two plane sextics to Fermat mod 5; their squaring maps are generically one-to-one since no nonidentity sign change preserves a sextic. Distinct pure sixth-power coefficient ratios rule out the two sextics being sign-conjugate. Their degree-twelve norms are thus reduced and distinct.

The displayed double equation has precisely the same signs on all divisor meridians. Those signs determine a quadratic character on an open of P²_C: contract any loop in P², perturb its bounding disk to miss codimension-two strata and to meet the excluded curves transversely, and express the loop modulo commutators as the sum of the local meridians. This proves equality of the two geometric covers.

## What was kept

The two sheet eigensummands are compared on one constructible central object. It is not sufficient merely to pair visible isolated roots or to know the permutation on the discriminant group. The free quotient gives trace equality even for nonisolated singularities, by retaining the local sheet mark at every cell. The result specifies the determinant cover, not the characteristic-zero Hodge correspondence for X₀³Y₀³.
