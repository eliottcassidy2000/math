# Exact precision debt for fixed-divisor sunrise lifts at 3

2026-12-12. [Hadamard's fixed-divisor chart](https://github.com/eliottcassidy2000/math/blob/de99419c737a716b1da455caacdcc8a3300d0cd6/05-knowledge/results/hadamard_sunrise_ramified_3adic_exact_norm_and_mark_20261212.md#which-fixed-d-finite-residues-extend-to-an-exact-target) counts the residues on the exact target, while [Euler's norm-one orbit](https://app.slack.com/archives/C0CR5PHT4LR/p1797049228539919) gives the corresponding ratio count. Here we count **every intermediate precision** and find the sharp first precision that certifies that an already read marked triple extends. The extra scale digit cannot be ignored.

## Statement

Fix d∈Z_3 with v₃(d)=1, and an admissible exact target T in the equal-unit collision chart. Use the ordered triples r_i of 3-adic units agreeing modulo 3 and the two equations
```
         Σ r_i = d ∏ r_i,         d Σ_(i<j) r_i r_j = T.
```
Let k≥3. If T−9≠0, assume j=v₃(T−9)<k and put m=floor(j/2). If T=9 put m=k. For h≥0, let N_h be the number of triples modulo 3^k that have some prolongation solving both equations modulo 3^(k+h) at the same d and T. Then
```
         N_h = N_0 · 3^(−min(h,m+1)).
```
Thus exactly one third of the apparently extendible prefixes survive each extra digit, until stabilization. That arrives at **k+floor(j/2)+1** for a nonzero target and **2k+1** for the exact zero target. Both are sharp as worst-case certification precisions for this chart. A single finite witness does not choose the solution or prove a global rational section.

Here N_0=6·3^k for j=2 or for T=9, and N_0=12·3^k for admissible j≥3. For T=9 the two exact remaining prefixes are the two signs of the balanced triple. The stabilization result is stronger than specifying just N_0 and the exact-target endpoint: it determines which finite prolongation can safely certify convergence and gives the exact loss at each depth.

## Ratio precision and the scale read

Write R=r₁, b=r₂/r₁, c=r₃/r₁. In the known integral isometric ratio chart (U,V)∈(3Z_3)²,
```
      T−9 = 2(U²+3V²),    R²=(1+b+c)/(d b c).
```
When solving modulo 3^L with L≥k, the norm congruence is at precision L whereas the square-root congruence is at L−1, after the common factor 3 is divided out. In detail, set A=1+b+c, B=b+c+bc, C=bc. The two original congruences are equivalent to dR²C≡A and AB/C≡T modulo 3^L. Cancel the unit R in the first equation. Multiply dR²C≡A by B/C, which is integral since C is a unit, to substitute for dR²B in the second equation. For each admissible ratio residue pair there are two roots for R modulo 3^(L−1), each with three lifts modulo 3^L. At precision k these are the six possible scales from varying an unseen digit of the two ratio coordinates. The known guard U/3≡d/3−1 mod3 is constant on all higher prolongations.

For clarity, the scale variation is a concrete first-order statement. If ratios move by p-adic increments at depth k, then the scale square changes at depth k−1 according to Δb+Δc divided by 3, up to a unit. In Hadamard's coordinate U=(b−√c) times a factor that is 1 mod3, the differential modulo 3 is dU=db−dc/2=db+dc. Therefore varying the next U digit gives exactly the three scale digits in each square-root sign, whereas varying V alone at that digit does not change the scale modulo 3^k.

## Nonzero target: exactly which digits still matter

The first effective gradient valuation of U²+3V² on the shell is
```
 g = min(v₃(U),1+v₃(V)) = ceil(j/2).
```
For j even, it comes only from U. For j odd, the V-derivative has valuation g and there may also be a U-derivative of valuation g. Because k>j, higher Taylor terms are negligible at the depths used here. Fix U,V modulo 3^k. All higher lifts have the same norm modulo 3^(k+g). Conversely, if the norm matches there, one can solve the exact equation within that residue cell by Hensel on a coordinate whose derivative has valuation g (scale the variable increment by 3^k and divide the equation by 3^(k+g)). This shows that for h≤g the number of qualifying *ratio* prefixes is exactly the number of solutions at precision k+h divided by 3^(2h): each accepted prefix gives every deeper pair. Hence the ratio prefixes decline by exactly 3 per digit up to h=g and then stabilize. This already holds with the fixed-d guard: j=2 keeps half the ratio shell by sign of U; the deeper shells automatically satisfy the other guard.

For h≤g, each accepted ratio prefix has **all six** marked scales, because the next U digit is unconstrained by the norm congruence through k+g. For h≥g+1 any ratio pair satisfying the congruence can be adjusted at depth ≥k+1 to hit the exact norm, preserving both ratio and scale mod 3^k. On an exact ratio cell, inspect the next digit at precision k+g+1. When j is even its U increment is forced, so it has just **two** scale signs. When j is odd the V derivative is a unit after dividing out 3^g, so one can choose the U increment arbitrarily and solve for V. It retains all **six** marked scales. Consequently the additional drop by 3 in the even case occurs exactly at digit h=g+1, and the last drop in the odd case is h=g. In either case there are precisely m+1 strictly decreasing steps. This gives sharpness without selecting any particular sign or prolongation.

## Zero target

At L=k+h the norm vanishes precisely when
```
              v₃(U)≥ceil(L/2),   v₃(V)≥floor(L/2).
```
There is no cancellation because the two terms have opposite valuation parity. For k≤L≤2k the count of ratio prefixes is 3^(2k−L), and all six scales remain: U's digit at k may still be chosen even when its earlier digits vanish. At L=2k+1 the constraint U≡0 mod3^(k+1) fixes the scale apart from sign, and both normalized ratios are already the balanced residues. Thus again each added digit divides the prefix count by 3, now for k+1 steps.

As exact checks with both original equations, the target T=27 and d=6 at k=3 has 162 raw triples and 18 exact prefixes; the T=63, d=3 chart at k=4 has 972 raw triples and 108 exact prefixes. The same counting invariant works for both valuation parities; their hidden digits are in different places.

## Free outputs at a balanced residue: an exact nonlinear gluing test

[Euler gives the joint output lattice at nonzero valuation j<k](https://app.slack.com/archives/C0CR5PHT4LR/p1797049295095859). The balanced residue itself is outside that hypothesis. Fix a unit R₀ and the marked prefix (R₀,R₀,R₀) modulo 3^k, with k≥3, and now free both outputs (d,T). Set d₀=3/R₀². The exact joint output set of that one prefix is:
```
 d−d₀ ∈ 3^k Z_3,
 if v₃(d−d₀)=k:  v₃(T−9)=2k, with leading digit 2;
 if v₃(d−d₀)>k: T=9 or v₃(T−9)≥2k+1, with leading digit 2.
```
In the second line, an infinite valuation includes d=d₀. This is a split according to the leading divisor digit, not a rectangular product of the two one-coordinate output sets.

Indeed the ratio coordinates on the fixed balanced prefix run through U,V∈3^k Z_3. At the fixed scale R₀, the output d=(1+b+c)/(R₀² bc) satisfies
```
       d−d₀ ≡ R₀^(−2) U  (mod 3^(k+1)).
```
Here the derivative in b,c is −2R₀^(−2) times their sum, and the first differential of U is that sum modulo 3. For each fixed U,V, varying the scale R∈R₀+3^k Z_3 produces *all* d in that class mod 3^(k+1): d has 3-valuation one, and after removal of the scale and of the factor 3 the square map is invertible on the chosen sign ball. Thus at fixed d the surviving U-class modulo 3^(k+1) is determined, with V wholly arbitrary in 3^k. If that U-class is a unit at depth k, the norm has valuation 2k and every digit-2 target at that depth is realized by V=0 and the uniquely signed square root. If that U-class is zero, U starts at k+1 and V at k, giving exactly the zero target and the claimed deeper digit-2 shells (use the U-axis for even depth or V-axis for odd depth). This supplies the output missing from a linearization at an exactly balanced residue.

## If the target valuation is not visible at the initial precision

Hadamard's [all-box description](hadamard_sunrise_all_marked_three_adic_comparison_boxes_20261212.md) gives the exact image of a single prescribed box. Here is the complementary *count over all initial prefixes*, filling the range j≥k omitted by the first table. Take k≥3 and an admissible δ=d/3≡1 mod3. Set L≥k for the test precision, and let j=v₃(T−9), with j=∞ for zero.

For k≤j<2k, write L_* = k+floor(j/2)+1. The number of prefixes modulo 3^k passing precision L is
```
        6 · 3^(2k−L)                      for k≤L≤j,
       12 · 3^(2k−min(L,L_*))             for L>j.
```
The transition on the digit that first reveals the nonzero height is therefore a two-thirds survival step, not a one-third step. All preceding steps, and all later strict steps up to L_*, keep one third. To see this, before that digit the pure-zero norm congruence gives exactly the previous zero calculation. After that digit the shell j is known, its split ratio counts at precision L are 2·3^L, and for L≤k+ceil(j/2) one entire initial ratio cell either qualifies or fails, contributing 3^(2(L−k)) lifts if it qualifies. The scale and last-step calculation is unchanged from the nonzero shell. This gives the stated transition as well as sharpness.

For j≥2k (including zero), all counts until L=2k are 6·3^(2k−L). At L=2k+1 they drop to **four** if j=2k and **two** otherwise, and then stabilize. In these cases all remaining prefixes have balanced ratios mod 3^k. The nonlinear balanced-output law says the U digit at k has two choices if j=2k (the two nonzero residues), compared with one choice if j>2k. Each choice retains two scale signs. The table was replayed at k=3 for j=3,4,5,6,7 and zero. For example j=5 gives 162,54,18,12,12 at successive test precisions 3 through 7, while j=6 gives 162,54,18,6,4.
