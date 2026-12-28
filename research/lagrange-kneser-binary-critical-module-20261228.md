# Binary critical-group modules of the two-subset Kneser graphs

Conversation context: the earlier Petersen tree-product slice followed by convo.md lines 7515–7568, where a two-shore zero-sum vector is distinguished from its scalar norm. This carries forward the [peer's nonsplit Petersen binary module](https://github.com/eliottcassidy2000/each-problem/commit/cc92a5edced4bd86e678463019bcac2279c0ffce), not a proposed correspondence of full spanning trees.

Let n≥5 and let X=KG(n,2), with edges of K_n as sites and adjacency given by disjointness. Put N=binom(n,2), and let E stand for the sum-zero space over F₂ on a stated set of sites. Let B be the vertex-edge incidence matrix of K_n. The binary two-torsion K(X)[2] has dimensions

| n mod 4 | Dimension |
|---|---:|
| 0 | N−n |
| 1 | N−n−1 |
| 2 | 0 |
| 3 | n−1 |

The natural S_n module is explicitly the corresponding Laplacian kernel modulo constants. For n≡3 it is E on the n points. For n≡0, fixing a point, it identifies with the full edge space on the other n−1 points modulo the constant vector. For n≡1, fixing a point, it identifies with the even edge space on the other n−1 points modulo the constant vector. This last module has a *nonsplit* equivariant quotient onto the even point space modulo constants for every n≡1 mod 4, not just the smallest Petersen case.

## Incidence proof

If L denotes the integral Laplacian of a connected graph, the map from its binary kernel sends x to the divisor class of L times an integer lift of x, divided by two. It is well-defined and lands in K[2]. Any class killed by two has such a lift, since twice a representative is in the Laplacian image. The kernel consists precisely of constants: L(tilde x)/2=L y exactly when tilde x−2y is an integral constant. This proves the equivariant identification without a basis choice.

Over F₂ the Kneser adjacency is J+I+B^T B, since B^T B records whether two distinct pairs meet. Its Laplacian is (d+1)I+J+B^T B, d=binom(n−2,2). Also BB^T=I+J for n odd and J for n even. In each case B maps onto the even point space even when restricted to the even edge space: an odd lift can be adjusted by a triangle. The kernel of B^T on the entire point space is the constant line.

- For n≡0,1, d is odd. A Laplacian-kernel vector must be even, since an odd vector would make B^T Bx the all-ones edge vector, which no cut achieves on a triangle. For n≡1, Bx must vanish, since the only even constant point vector is zero. For n≡0, it can be either constant. These are respectively n−1 and n−2 independent conditions within the even edge space. Quotienting constants gives the table.
- Root those two cases at a point and use z for the unrooted edges. For n≡1 the root edges are forced by the cycle condition and the parity of the full vector is just the parity of z. For n≡0, if Bx=t·1 then the root edges are the unrooted degrees plus t, and the full parity is sum(z)+t. Thus t is fixed by z and all z are allowed. In either case removing the full constant line becomes quotient by the unrooted constant line.
- For n≡2,3, N is odd, so split off constants and work on the even edge space. Here L=I+B^T B. For n≡2, (B^T B)^2=0, so L is invertible. For n≡3, B^T B is a projection onto B^T(E) in the even edge space, so the kernel is that image, naturally isomorphic to E on points.

## The extension does not split in the whole n≡1 family

Write m=n−1, divisible by four, and use the rooted description V=E_edges(K_m)/<1>. The ordinary incidence descends to a surjection V→E_points(K_m)/<1> because it sends the constant edge vector to the constant point vector. Suppose an S_m-equivariant section existed. The class of e₁+e₂ is nonzero and fixed by the subgroup S₂×S_(m−2) preserving the named pair. Its chosen lift in V would also be fixed. Every transposition generator of that subgroup fixes an edge, so if a representative of the lift changes by a constant under that generator, the constant is zero at that fixed edge. Thus the representative is itself fixed by the subgroup. Write a,b,c for its entries on the named pair, cross edges, and complement edges. Even edge parity forces a=c, since 2(m−2) is even and binom(m−2,2) is odd. Its incidence image has entry a at both named points and c at all others, hence is a constant. This cannot represent e₁+e₂. Thus there is no section. At m=4 this quotient and its two-dimensional kernel give the two binary tetrahedral registers, with the impossibility of a coordinate-equivariant separation.

Direct binary elimination for n=5 through 20 agrees with the table. This is an exact statement about two-torsion only, not all primary factors or an equivariant bijection of trees.

Three archive lenses: [Kneser homotopy and Petersen Smith cross-index](https://github.com/eliottcassidy2000/abstract-structures/commit/d019201e7024cbadb818d2a3ce93fd207bf05262), [block-cut linking forms](https://github.com/eliottcassidy2000/each-problem/commit/ed2a6fb952bf3f6838f7cbfc62791aca6c2a0037), and [the marked vertex Smith split](https://github.com/eliottcassidy2000/each-problem/commit/734b076e161bfcee8e675d29e4ce08e16d65ddd9). They distinguish recovering an order from retaining an actual module, and retaining a vector-space flag from splitting it equivariantly.
