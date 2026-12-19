# One Laurent module remembers both cycle seams and every height

This refines the seminar's [positive seam](koizumi-positive-cycle-complete-smith-form.md) and [negative seam](koizumi-negative-cycle-all-height-smith-law.md) integral calculations for the signed domino strips of the [attached Koizumi paper](https://app.slack.com/archives/C0CR5PHT4LR/p1797653913073569). Instead of comparing two determinant values, retain the entire seam parameter before specializing.

Let Λ=Z[t,t⁻¹]. On a cycle of size h=2m, use a forward cyclic shift S with S^(2m)=t and adjacency S+S⁻¹. At t=±1 this gives the usual symmetric seam weights. At other values it is a **Laurent transfer presentation**, not a claim about a symmetric real-weight tiling board. For n≥1 use n−1 physical layers with ordinary vertical edges. Put d=gcd(m,n), r=n/d, N_r=1+t+⋯+t^(r−1). The cokernel of **each** checkerboard block over Λ is
```
(Λ/(t^r−1))^(d−1) ⊕ Λ/(N_r(t)).
```
This is an explicit presentation, not an invocation of Smith form over a non-PID.

## Proof with the physical layer mark retained

Write a linear relation at every interior layer with artificial zero layers at both ends. Unit off-diagonal layer blocks eliminate all but the first layer and leave u_n(S+S⁻¹), where u₁=1, u₂=x, and u_(j+1)=x u_j−u_(j−1). This elimination is integral over Λ: each elimination solves a block variable with coefficient 1. In either checkerboard block, the first-layer cycle marks occupy one parity class, and the terminal relation has the parity indicated by the recurrence. The Laurent identity
```
u_n(S+S⁻¹)=S^(-(n−1)) (1+S²+⋯+S^(2n−2))
```
removes that parity change by the unit shift. For either parity let y=S². Then y^m=t and the quotient presentation is Λ[y,y⁻¹]/(y^m−t, 1+y+⋯+y^(n−1)).

The latter relations imply y^n=1. Write m=dm', n=dr, and choose integers a,b with am'+br=1. The binomial relations y^m=t and y^n=1 are precisely t^r=1 and y^d=t^a: one direction uses that identity and the other uses am'≡1 mod r. Reduce modulo them. Since gcd(a,r)=1, the sum of powers of t^a up to r−1 is N_r. Hence the remaining relation is N_r·(1+y+⋯+y^(d−1)). Its y-multiples add no extra relations: y times this vector differs from itself by N_r(t^a−1)=0. The parent degree-d module is free over Λ/(t^r−1), and the marked all-ones vector is primitive, so splitting off that one vector gives the formula. The n=1 empty strip also gives zero by the formula.

## Specializations and the older overlap-lattice comparison

- t=1 gives Z^(d−1)⊕Z/r, including vanished determinants. At odd n, d=gcd(h,n).
- t=−1 and r odd gives (Z/2)^(d−1); the final slot dies because N_r(−1)=1.
- t=−1 and r even gives Z^d; both relations vanish. This recovers the negative even-height transition without determining torsion from a determinant.
- Over any field, a unit t with t^r≠1 gives no cokernel. For t^r=1, t≠1, every one of the d slots survives; at t=1 the last slot survives exactly when the characteristic divides r. These are evaluation statements on a given seam, not a search for seams.

At odd height, the positive and negative integral lattices therefore have the same mod-2 read, but for a precise reason: the negative cokernel is the reduction of the positive one modulo 2 along the **same** marked universal module. The odd cyclic slot at the positive seam vanishes in this comparison. This is the older overlap-ledger distinction between preserving the named coordinate lattice and separately reproducing the cardinalities.

Checked 672 checkerboard kernels directly over F₃,F₅,F₇, using all nonzero twists, 2≤m≤5 and 2≤n≤8 on both checkerboard blocks. The polynomial argument proves the full Laurent presentation.
