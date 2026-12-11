# Rank-two gain comparisons can require three loops

An extension of [Gauss's scalar two-cycle obstruction certificate](https://github.com/eliottcassidy2000/math/commit/cc4cc5a4710b8c3174a640e793475f2227e0fb32). The number of independent graph cycles required for a local compatibility test changes when the vertex carries a linear space. This note handles **invertible** matrix gains over Z_p; noninvertible tree transmissions require a separate treatment.

## A sharp loop bound

Give each directed edge u→v a reading x_v−A_e x_u=b_e, with x_v in Z_p^d and A_e in GL_d(Z_p). One may work either exactly over Z_p or modulo p^D, D≥1. If a connected comparison is inconsistent, there is an inconsistent connected subchart with at most **d+1** independent cycles. If the full equations are compatible over Q_p but have no integral solution (or fail a specified p^D test), **d** cycles suffice. Both bounds are sharp for d≥2, even with determinant-one unipotent gains.

Fix any spanning tree of the underlying graph. Because every gain is a unit matrix, solve the tree readings from a root vector x; all other vertex variables are integral affine functions of x, also modulo p^D. Every non-tree edge then supplies a block of d linear scalar equations in the same d root coordinates, equivalently a fundamental-loop condition (I−F)x=b up to a unit factor. Let L⊆Z_p^d be the module of row functionals from all chord equations. It is free of rank at most d, and a basis can be chosen from the original rows: choose a subset spanning L/pL and lift by Nakayama (or unit-pivot elimination in a lattice basis). This uses at most d chords.

If the chosen basis equations themselves have no solution, their chords certify failure. Otherwise either all original right hand sides equal their forced Z_p-linear combinations of basis values, in the respective coefficient ring, or one original row exposes a disagreement. In the latter case add its chord. This gives at most d+1 chords. If all equations are rationally compatible, their right hand sides already satisfy those combinations over Z_p, so the extra chord is never needed. Reattaching the tree makes the subchart connected and does not add a cycle. These are topology/arity bounds; they do not bound the number of tree edges needed or the valuation at which failure appears.

## Sharp examples at arbitrary visibility depth

In rank d, take the scalar rows x_i=0 for all 1≤i≤d and the additional row ∑x_i=1. All proper subfamilies are integral, but the full family is inconsistent; hence d+1 loops are required. For rational compatibility with integral failure, instead use x_i=0 for i<d and ∑_(i<d)x_i+p x_d=1. The full system has rational solution x_d=1/p, with all other coordinates zero, whereas every proper subfamily has an integral solution. Now d loops are required.

To realize any of these rows ℓ(x)=c as one determinant-one loop, choose a primitive vector v in ker ℓ (there is one in each example since d≥2). At any depth h≥0 take the gain I−p^h vℓ and right hand side p^h c v. The rank-one perturbation squares to zero, so the gain is unipotent and invertible. The reading is precisely the scalar equation after canceling p^h and a unit coordinate of v. Thus all rows vanish at depth h, and failure appears at h+1; every proper subfamily remains exactly soluble. If loops in the base graph are disallowed, replace each by a triangle with two identity, zero-right-hand-side edges. The same arity is then a statement for simple underlying graphs.

## A literal three-loop failure on the marked companion address plane

In the [formal mod-5 level-11 comparison](riemann_noncommuting_clock_norm_rank_three_to_five_hodge_petersen_20261211.md) the two companion reductions in the affine basis are g₂=[[2,1],[0,1]], g₃=[[3,1],[0,1]]. Their product is the translation [[1,3],[0,1]]. Use these three gains as separate loop tests. The first two right hand sides are zero; the third is (1,0). In coordinate form over F₅ the nonzero scalar rows are
```
−x−y=0,   −2x−y=0,   −3y=1.
```
Any pair is soluble, since its two functionals are independent. All three are not: the first two force x=y=0. Thus pairwise loop compatibility already fails to detect a genuine triple obstruction on this exact two-slot carrier, even though the individual gains are invertible mod 5. This is a formal finite comparison of reductions of distinct local frames, not a common crystalline antecedent or a global absolute-shtuka construction.

Independent finite enumeration verified both sharp families and every deletion at p=3,5,7 and d=2,3,4 (18 families).
