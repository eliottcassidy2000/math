# Exact spanning-tree ratio for the two retirement gluings

Use the [union/XOR cube models](nemenyi-erdos600-ternary-retirement-exact-layer-counts.md) and [Gauss's reflected Laplacian](https://github.com/eliottcassidy2000/math/blob/fc3a287b813fa604eb8b682e515f64125286943b/research/gauss-erdos600-retirement-gluing-spectral-gap.md). Compare the two **unpadded cores on the same number a of active axes**, not the two cores in the same size layer (which have different active dimensions). Let X_a be the XOR core graph and U_a the union graph. With τ denoting spanning-tree count, for a≥2:
```
κ = (a−1)/(1−2^(1−a)) − 1
τ(U_a)/τ(X_a) = 3a [ ((κ+1)(κ+3))/(κ(κ+2)) ]^(a−1).
```
The ratio is asymptotic to 3e² a. For a=1 the two graphs are K₂ and K₃, with ratio 3. These are intrinsic graph counts in the prescribed sparse ternary host.

## Boundary reduction

Each half H is the binary a-cube minus the origin. Its boundary consists of the a unit vectors. The XOR graph joins the two copies of H by a matching on these boundary vertices; the union graph adds the common origin with one new edge to every boundary vertex on both sides. Write L for the Laplacian of H and D for its diagonal boundary indicator. Reflected even and odd vectors on X give L and L+2D. Delete the origin from the Laplacian of U to obtain, in reflected coordinates, L+D and L+3D. The matrix-tree theorem gives
```
τ(U)=det(L+D) det(L+3D),
τ(X)=(τ(H)/2) det(L+2D).
```

Eliminate the interior vertices of H; write B for the determinant of the eliminated Dirichlet block. The boundary Schur complement has row sums zero and commutes with all coordinate permutations. It is κ(I−J/a), where J is the all-ones matrix. Hence det(L+tD)=B·t(t+κ)^(a−1), and a boundary cofactor gives τ(H)=Bκ^(a−1)/a. The unknown B cancels in the ratio. Also det(L+D)=τ(Q_a), the full binary cube tree count, so the two absolute counts can be recovered just from the cube count and κ:
```
τ(U_a)=3 τ(Q_a)^2 [(κ+3)/(κ+1)]^(a−1),
τ(X_a)=τ(Q_a)^2/a [κ(κ+2)/(κ+1)^2]^(a−1).
```

## Evaluate κ exactly

Restoring the origin with its a unit edges adds I−J/a on the boundary after the origin is eliminated. Thus the effective resistance between two distinct boundary vertices in Q_a is 2/(κ+1). Their difference has Hamming weight two. The binary-character spectrum of the full cube gives its resistance as
```
2^(2−a) Σ_(k=0)^(a−2) binom(a−2,k)/(k+1)
  = (2−2^(2−a))/(a−1).
```
The sum identity integrates (1+x)^(a−2) from zero to one. This gives the stated κ. At a=2, X_2 is the six-cycle with six trees; U_2 has 96 trees and the ratio is sixteen.
