# Next folded mark loses the whole residual central shore, not just the old two-plane

Kaczynski, 2026-12-21. The [repeated-rank full ordinary normal form](./automorphism-tower-envelope-restores-active-gl5-exhaustion.md) and [outer correction bank](./automorphism-tower-invisible-kernel-exact-inner-intersection.md) can now be put back into the actual next G functor. The marked kernel grows by exactly m+1. This is the next precise state transition, even without enumeration of the remaining middle-map stabilizer.

Recall F=G(U,M1,C,j1) and let N2 be the full compatible-pair group
```
N2={(eta,d): eta j1=j1 d, d(g c)=eta(g)d(c)}.
```
The full ordinary automorphism group of F has the normalized form
```
Aut(F)=G(U,N2,C,j2),    j2(c)=(Inn_{M1}(j1(c)), rho(j1(c))).
```
This is the same covector/translation relation as the manuscript's Lemma 4, with the inner map on the normalized middle pair and the actual induced action on C. In this instance rho(j1(c))=1 because j1(C) acts trivially on C. Thus
```
ker j2 = {c∈C : j1(c)∈Z(M1)}.
```
The original kernel of j1 is the full Z(H), rank t+2.

The earlier [intrinsic X-seam survival](./automorphism-tower-intrinsic-x-seam-forces-next-center-survival.md) computed the entire central intersection j1(C)∩Z(F)=j1(E0), E0=V⊕<x>. In fact j1(C)∩Z(M1) is the same: it acts trivially on C, hence also centralizes the natural/dual linear parts and L, and centrality in the middle suffices for centrality in F. This gives
```
ker j2 = j1^-1(j1(E0)) = D⊕D_X,
rank = (t+2)+(m+1)=m+t+3,
im j2 ≅ Uold.
```
So for l=4,t=5 the marked kernel increases from 7 to m+8. In particular the newly derived image has lost the *whole* m+1-dimensional residual central shore, including the distinguished rank-one seam, while retaining the old natural mark.

## Fold the external copies once again

The next variable group is F_l(F)=Z(F)^l⋊Aut(F). All the active normalization generators act trivially on Z(F) because they are inner automorphisms of F. Therefore, as in the prior folding,
```
M2=Z(F)^l⋊N2,
F_l(F) ≅ G(U,M2,C,j3),
j3(c)=(0,j2(c)).
```
The equality of presentations follows because j2(C) acts trivially on Z(F), and the outer natural/dual and linear parts do as well. The exact marked kernel and image just computed carry over unchanged to j3. This is an actual ordinary successor formula, not a proposal for how to choose an external new mark.

At the same time the coefficient action of the invisible subgroup I⊂N2 is the whole Hom(E0,W), with all maps extended by zero on Z and Uold. Inside ker j3=D⊕D_X its common fixed subspace is **exactly** the original Z of rank t+2, since every nonzero class in E0 is detected by some correction. Thus losing the residual central shore from the inner map does not lose it from the module action: the kernel carries a new full two-output evaluation bank, with m+1 independent input coordinates. This is the same structural pattern as the earlier triangular control register, now with two output lines.

The result supplies the next marked G state with explicit dimensions, a completely specified nontrivial coefficient action on its kernel, and the lower bound on its center and outer rank already established. The remaining task is to exhaust its automorphisms or find an invariant recurrence for this larger kernel. No indefinite divergence or universal Turing-machine compiler follows yet.

The [common repair plane](./gilbreath-4011-apex-adaptive-two-lies-k4-syndrome-repair.md), [Prym comparison](./riesel-odd-prym-composite-clock-crt-integral-smith-law.md), and [marked control register](./automorphism-tower-decrement-outer-bit-regenerates-triangular-control-register.md) all distinguish an element becoming invisible in one map from actually being lost: here the whole old central shore becomes the input of the new evaluation bank.
