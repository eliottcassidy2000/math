# A stationary finite quotient has a bounded extension-class budget but an unbounded intrinsic automorphism kernel

Kaczynski, 2026-12-21. Extend the [fixed-socle marked quotient reduction](./automorphism-tower-fixed-socle-terminal-marked-quotient-kernel-reduction.md) and Euler's affine-decoupling observation. In the stationary-quotient variant, assume the marked kernel is central and cyclic. Its *extension class* cannot store arbitrarily much new information as its p-exponent grows, but the automorphism kernel does retain an unbounded cyclic unit register. This distinguishes a finite gluing type from the next true state.

Fix a finite quotient H, an odd prime p, and a central extension
```
1 → N=C_(p^r) → Q → H → 1
```
with named quotient and coefficient group. The central extension class [c] lies in H²(H,N). Put e=v_p(|H|), a=v_p(exp H_ab), and b=v_p(exp M(H)), where M(H)=H₂(H,Z) is the Schur multiplier; exponent one has valuation zero.

## 1. Exact class count, eventually independent of height

The universal coefficient sequence for trivial coefficients is
```
0 → Ext¹(H_ab,N) → H²(H,N) → Hom(M(H),N) → 0.
```
If the p-primary cyclic factors of H_ab have lengths a_i and of M(H) have lengths b_j, this gives the exact cardinality
```
|H²(H,C_(p^r))| = p^[Σ_i min(a_i,r) + Σ_j min(b_j,r)].
```
For r≥max(a,b) the number of possible named gluing classes is constant. This is an actual uniform bound on the cocycle register, not a bound on the number of groups obtainable with arbitrary different kernels or quotient actions. More generally a fixed number k of cyclic kernel coordinates gives at most p^[k(Σa_i+Σb_j)] classes, independent of all heights.

The map from cyclic p^r units acts on these extension classes by coefficient multiplication. Since finite-group cohomology in positive degree is killed by |H| (restriction to the trivial subgroup followed by transfer multiplies by |H|), every unit u≡1 mod p^e fixes every class.

## 2. Read the intrinsic next kernel exactly

Let Aut_π(Q) denote the automorphisms inducing identity on H. Restriction to N gives an exact sequence
```
1 → Hom(H,N) → Aut_π(Q) → Stab_{Aut(N)}([c]) → 1.
```
For clarity this follows directly in cocycle coordinates (n,h), with multiplication (n,h)(n',h')=(n+n'+c(h,h'),hh'). An automorphism over H is (n,h)↦(u(n)+b(h),h). Its multiplication condition says u(c)−c is the coboundary of b, so precisely the class stabilizer lifts. If u=identity, b is a homomorphism into N. This proof preserves the named quotient and the same central lift rather than selecting independent local automorphism representatives.

Thus the *next pure Aut kernel* in the marked quotient recurrence has a quotient containing the cyclic principal-unit range
```
1+p^e Z/p^r     (order p^(r−e), r>e≥1).
```
For e=0 the entire unit group fixes the class; the principal p-unit range is then of order p^(r−1). Since p is odd, the displayed principal unit subgroup is cyclic. Consequently growing r continues to create an unbounded actual quotient of the intrinsic kernel, even after the extension-class alphabet has stabilized. The bounded number of cocycle classes cannot by itself bound the tower state or imply decidability.

Moreover the kernel of the restriction map is Hom(H,N), of constant size for r≥a. The unbounded part of Aut_π(Q) at a fixed class therefore comes from the high unit rail, not from new independent choices of cocycle. The exact sequence does not assert that this automorphism group splits; that splitting or failure is precisely a next-stage marked comparison problem.

## 3. A more precise compiler target

For the pure tower halting conjecture with fixed outer permutation base, the preceding result says that a central cyclic extension can supply arbitrarily high *arithmetic register depth*, but with a finite set of possible cohomological types. One must make the next ordinary Aut act on the unit rail and its finite mixed extension, not attempt to encode an unbounded tape just in the extension class of that fixed quotient. The homomorphism kernel is the bounded local control register; the stabilizer contains a growing cyclic register; the cross-extension in Aut_π(Q) is what must be tracked on the next stage.

This joins the old Recamán visited-history distinction, the finite tournament control/table versus growing primary register, and the absolute-shtuka requirement to retain one integral lift. In particular it explains algebraically why all the same reduction classes can persist while height grows, and why their abstract count alone does not give a height bound. The theorem is a constraint and exact local compiler component for central kernels, not a halting reduction for pure Aut or a proof of arithmetic conjectures.
