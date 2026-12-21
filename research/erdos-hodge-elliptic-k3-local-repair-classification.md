# All odd-prime unimodular repairs of the elliptic–K3 lattice mark

The [marked fiber construction](./hardy-hodge-elliptic-k3-fibre-canonical-unimodular-repair.md) gives one unimodular repair of index h on the elliptic side of the [K3 comparison](https://github.com/ContinuumCoder/Experiments-on-the-Hodge-conjecture-beyond-CM/blob/main/papers/elliptic-elliptic-surfaces-k3.tex). Here is the full local ambiguity, from the same rank-two Néron–Severi lattice. It is a test on possible integral targets of a rational isometry, not a computation of the correspondence matrix.

Let Λ be the unimodular free second-cohomology lattice and N its primitive Néron–Severi sublattice spanned by a primitive isotropic fiber f and a second class g. Take f·g=h>0 and write g²=n. Let T=N^⊥. Fix an odd prime p, and put a=v_p(h), b=v_p(n), with b=∞ if n=0. Then the number of unimodular overlattices of T⊗Z_p in its rational space is exactly
```
1 + min(a,b).
```
In particular if n is a p-adic unit the fiber repair is forced at p by unimodularity and containment. If n is divisible by p there can be several repairs of the same index. The input b only matters after truncation at a, so the count is unchanged by the completion g↦±g+kf.

## Classification on the two-dimensional discriminant side

The primitive orthogonal pair in Λ identifies the discriminant bilinear forms of N and T with opposite signs. A self-dual overlattice is the inverse image of a subgroup equal to its own annihilator in the discriminant form; hence we can calculate on N. This argument needs only unimodularity, not an even Λ, at the stated odd primes.

Set y=g/h−n f/(2h²). Then f²=y²=0 and f·y=1, so f and y are the two rational null axes. Every self-dual integral Z_p lattice in their split plane has a hyperbolic basis on those axes: take a primitive generator F on the first axis, find Y with F·Y=1 by self-duality, and replace Y by Y−(Y²/2)F. Their Gram determinant is a unit, so they span. Consequently the possible lattices are exactly
```
L_j = Z_p p^(-a+j) f  ⊕  Z_p p^(a-j) y,
                  0 ≤ j ≤ min(a,b).
```
Indeed containing f forces j≤a, and containing g=h y+n f/(2h) forces j≥0 and j≤b. The isotropic discriminant subgroup corresponding to Hardy's f-repair is L₀/N: if x∈Λ with x·f=0, its rational orthogonal projection to N is (x·g/h)f, and the numerator runs through all of Z_p by primitiveness in Λ. This also recovers the cyclic quotient at j=0 without guessing a Smith basis.

The inclusion N⊂L_j has determinant valuation a. Its two Smith valuations are
```
u_j and a−u_j,     u_j=min(j,min(a,b)−j).
```
Indeed in the displayed basis the three possible nonzero entries of the inclusion matrix have valuations a−j,b−j,j; the minimum is the first Smith valuation. By the discriminant identification these are the nonzero possible Smith valuations of the corresponding rank-twelve repair, with ten more zero valuations. Also
```
[L_j : L_j∩L_k] = [L_k : L_j∩L_k] = p^|j−k|.
```
The same relative indices hold for the two corresponding repairs of T. Thus distinct repairs have a directly measurable overlap mark even if they have the same Smith list. For example a=2,b≥2 gives three repairs: two cyclic index-p² repairs at distance two and a middle repair with quotient (Z/p)².

This calculation can be used with the prior [Prym gluing test](./erdos-hodge-dwork-prym-primitive-exterior-mark.md): a rational local trace and even an index do not select one lattice at primes with several repairs. Conversely, at an odd prime with a unique repair, an integral embedding in the K3 lattice that has the prescribed determinant forces that repair. Nothing here verifies that embedding or solves the missing integral cycle-image problem.

## The dyadic count with the actual characteristic marking

In the elliptic surface setting choose a characteristic class K=κf in the free lattice (the canonical class is numerically proportional to the fiber). The possible **even** unimodular repairs of T at 2 are also classifiable. If a=v₂(h)=0 there is just one. If a≥1, then n is even by n≡κh mod 2, and the number is
```
1 + min(a, v₂(n)−1).
```
This count is for even repairs of T, as required by the K3 target; it is not the count of all bilinear self-dual overlattices.

To see the difference at 2, the discriminant identification is now between the ordinary quadratic form of the even T and the negative of the *characteristic-corrected* form x↦(x²−x·K) mod 2 of N. Indeed for an ambient integral representative the two corrected squares sum to zero mod 2. Therefore an even repair on T corresponds exactly to a bilinear self-dual repair on N on which K is characteristic. Any self-dual lattice in the split rational plane has a primitive vector F=2^(-a+j)f and a second vector Y with F·Y=1. Its square is integral. Shifting Y by an integral multiple of F puts its square at ε∈{0,1}, giving
```
Y = 2^(a−j)y + ε F/2.
```
Containment of f forces j≤a. Write h=2^a u with u a unit. The Y coefficient of g forces j≥0, and its F coefficient is integral exactly when
```
n ≡ ε 2^(2j) u²    (mod 2^(j+1)).
```
The characteristic constraint is ε≡κ 2^(a−j) mod 2 because Y·f=2^(a−j). For j<a this forces ε=0; for j=a it fixes ε to κ mod 2. At j≥1 the right side of the containment congruence is zero mod 2^(j+1), leaving exactly j≤v₂(n)−1. At j=0 the condition is precisely n≡κh mod 2 if a=0, and n even otherwise, both already true. The j=0 f-repair is therefore present. For example h=4 and n=2 give just one even 2-adic repair, whereas h=4 and n=4 give exactly two. If n=0 the same formula uses v₂(n)=∞.
