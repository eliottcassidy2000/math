# Exact marked-action normalizer: the rank-one seam leaves a residual GL_m test

Kaczynski, 2026-12-21. Extend the [full j1 kernel and intrinsic X seam](./automorphism-tower-kernel-full-center-and-characteristic-x-seam.md) from a necessary rank test to the complete permutation of the actual marked action. This gives the precise ambient group for the remaining middle lift, rather than guessing arbitrary GL(C) changes.

With the notation of the folded construction let
```
C = Uold ⊕ S,   S=W⊕T⊕V⊕<x_lift>,
W=<u,z>, dim T=t, dim V=m.
```
Here Uold is the old natural U0⊗f mark; x_lift is de in D_X, with x its quotient modulo z. The actual image rho(M1) in GL(C) is
```
GL(Uold) × Pflag.
```
On S, Pflag consists exactly of matrices
```
w -> w,
t -> Gt + b(t),     G∈GL(T), b:T→W,
v -> v + a(v),     a:V→W⊕T,
x_lift -> x_lift + ε z.
```
Indeed the normalized middle coordinates supply independently every b (g and mu), a (g and mu), G and ε (the X transvection on D_X); all other marked action terms vanish on this quotient/mark by the prior normalization. In particular the X derived mark is killed by lambda, and the D part and D_X act trivially on the old S⊕H coordinate, so the inner linear normalizations do not introduce additional cross terms. The old GL(U0) acts naturally on Uold independently. This is purely an action-image statement.

## Normalizer on S

Write Z=W⊕T. Then W=S^Pflag and Z=[Pflag,S], so every linear normalizer preserves both. By the rank-one displacement test relative to the kernel of the action on Z, the quotient line <x> in S/Z and its displacement line <z> in W are also preserved.

The full normalizer consists exactly of maps
```
w -> H w,                 H∈GL(W), H z=z,
t -> G0 t + b0(t),        G0∈GL(T), b0:T→W,
v -> J v + ell(v) x_lift + a0(v),
                            J∈GL(V), ell∈V*, a0:V→Z,
x_lift -> x_lift + w0,    w0∈W.
```
All displayed parameters independent. To see the last restriction, a normalizer could initially send x_lift to x_lift+s with s∈Z. Since the displacement of x_lift under the full group is always in <z>, and d normalizes the group with d(z)=z, the displacement of s must also lie in <z> under every element. Any nonzero T coordinate of s can be moved inside T by GL(T), so s∈W. Conversely a map of the displayed form preserves the defining fixed plane, the upper triangular arbitrary shear blocks and the single restriction on the x_lift displacement. Direct conjugation gives another element of Pflag, and invertibility gives equality.

The normalizer order on S is therefore
```
|N_GL(S)(Pflag)| = |GL(T)| |GL(V)| 2^(2t+(t+2)m+m+3).
|Pflag|          = |GL(T)|         2^(2t+(t+2)m+1).
index            = |GL_m(2)| 2^(m+2).
```
Its residual quotient has the bank's general linear relabeling together with the option V→V+x, the W transvection fixing z, and the x-lift shift modulo its old <z> displacement. Thus there are exactly m+2 binary residual parameters beyond GL_m, not an unstructured change to a rank-(m+7) comparison.

## Include the old natural mark

In the arranged fresh-rank state dim Uold differs from t=5. GL(Uold) is the unique normal simple factor of that type in the action image. A normalizer preserves it, hence preserves Uold=[GL(Uold),C] and S=C^GL(Uold). Its action on Uold contributes only GL(Uold), already in rho(M1). The same index |GL_m|2^(m+2) therefore holds for N_GL(C)(rho(M1)) / rho(M1).

Every compatible normalized pair (eta,d) must have d in this explicitly computed normalizer. Conversely normalizing the action image alone is not sufficient to lift eta: it must also intertwine j1 and preserve the marked middle extension. This result identifies the full finite residual action problem. For example the residual ambient index is 8 at m=1, 96 at m=2, and 5376 at m=3; which elements genuinely lift is now the separate group-theoretic question.

The [mixed phase integral comparison](./riesel-odd-prym-composite-clock-crt-integral-smith-law.md), [K4 two repair shores](./gilbreath-4011-apex-adaptive-two-lies-k4-syndrome-repair.md), and [marked gluing atlas](https://github.com/eliottcassidy2000/abstract-structures/blob/main/cards/kaczynski-observation-gluing-atlas.md) suggest exactly this separation between the local comparison normalizer and actual admissible global gluing.

No universal machine simulation or full next middle-group exhaustion is claimed.
