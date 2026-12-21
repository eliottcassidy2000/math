# The split ternary tower has a closed first-complete law at every height

In the minimal-field perfect rotation family p=3, e=1, count the seed as rung zero. The first complete rung is
```
T=1:                           5
T=3 or 5:                      T+4
odd T≥7:                       T+5
even T≡4 (mod 6):              T+4
all other even T:              T+3.
```
This extends the [checked small heights](https://github.com/eliottcassidy2000/math/blob/45a18891ebc8d994bd7792a3cdde2450c6e9861e/research/heraclitus-perfect-rotation-split-ternary-first-complete-rung-five.md) and [heights eight through thirteen](https://github.com/eliottcassidy2000/math/blob/463e2e2b9e9fc2f75c78e7f3faaa93e7d8590ade/research/gauss-split-ternary-first-complete-heights-eight-through-thirteen.md). In particular every sufficiently large odd height with T≡1 or 5 mod 6 completes one rung later than its even successor. The lifetime is linear, but the source rank is not fixed: one new binary character is deposited every three live bank launches.

## Exact live bank recurrence

Put k=F₂, L_d=GL_d(k), and B_(d,b)=(k^d⊗k^b)⋊L_d (only the first leg acts). For b≥3 let
```
P_b=(k^(b+1)⊗k^b)⋊(L_(b+1)×L_b),
W_b=P_b²⋊C₂, with whole-factor exchange.
```
The ordinary successor of B_(b+1,b) is P_b; P_b is perfect, directly indecomposable and complete. This uses the [transvection proof of natural-module cocycle vanishing in d≥4 and compatible tensor motions](https://github.com/eliottcassidy2000/math/blob/f313d35862349a5faa27bd5c365f89a631c0b597/research/nemenyi-split-ternary-trivial-scalar-step-and-heights-eight-nine.md). To obtain completeness of P_b even at b=3, restrict a cocycle to L_(b+1), normalize it there (b+1≥4), and then use absence of L_(b+1) fixed vectors. The two tensor axes have different simple quotient types, hence no exchange and no graph-automorphism compensation. W_b is complete and directly indecomposable: its characteristic perfect residual is P_b² with trivial centralizer, and the restriction map to Aut(P_b²)=W_b is already supplied by inner automorphisms. Its abelianization is C₂.

Different b use distinct unordered pairs of simple quotient types {L_b,L_(b+1)} (strictly increasing orders), hence the P_b cannot exchange across b; a W_b has two copies of each type instead of one. None can exchange with a one-axis bank, whose quotient by the elementary translations is simple. The same test separates the terminal square used below, whose two axis types coincide; it also separates the exceptional b=3 terminal with its different translation dimension or constituent types. For a product of centerless factors, a coordinate projection of a direct factor is normal and commutes with the product of the other projections. Their overlap is central; thus only repeated isomorphic directly indecomposable factors exchange. The original J is distinguished by its nonabelian minimal normal core: the other affine banks and wreaths have characteristic elementary translation groups with trivial centralizer, hence no nonabelian minimal normal subgroup. These facts justify the ordinary product calculations even when many different stages coexist.

At rung 3 and T≥2 the state is J×C₂⁴×C_(3^(T−2)). A positive remaining ternary exponent supplies one C₂ at the next step. Binary dimension d≥2 contributes B_(d,b), where b is 3 (the three J characters) plus the binary abelianization rank of the current centerless deposits. A lone C₂ instead contributes a *central* C₂^b, since GL₁(2) is trivial. The contributions of the other factors are exactly their ordinary successors. The Hom action is trivial because the incomplete banks and the premerger copies of P_b are perfect, and W_b is complete. No ternary Hom appears because all source abelianizations have exponent at most two.

Number the rectangle launches by h=0,1,…, at odd rungs n=3+2h. As long as a launch is still part of the live rectangular process (including the last even-T launch), write h=3q+r with 0≤r≤2. Its center dimension is d=4+q and its source rank b=3+q. Its deposits before launch are:
* one P_i and one W_i for each 3≤i<b;
* exactly r copies of P_b.

To check induction, start at h=0 with no deposits. At r=0 or 1 the next step creates B_(b+1,b) and cannot swap the zero or one old copy. At r=2 the next step creates B_(b+1,b) while the two old copies acquire their swap W_b. In the step after launch the one-axis bank becomes the next P_b. At r=2 that is the third copy ever created, separate from the already merged pair. Meanwhile the lone C₂ at the intermediate even rung reads the *new* character of W_b, and the positive odd rail adds one binary dimension, so the next launch has d=b+2 and source rank b+1. Thus each b has exactly three launches before the rank increases. No fourfold wreath or cross-rank exchange arises.

## Terminal parity

For even T≥2, the last rectangle launches at rung T+1 with h=(T−2)/2. The preceding ternary update contributed the last additional C₂, so the center dimension is still b+1, and the odd rail is now trivial. The center is gone at the next step; the bank completes one step after that, at T+3. If h≡1 mod 3, this is only the second P_b, and the equal copies gain their swap one step later. For h≡0 there is only one copy, and for h≡2 the old pair has already swapped while the last rectangle was becoming linear. The extra condition h≡1 is exactly T≡4 mod 6.

For odd T≥3, the last rectangular launch is at rung T, with h=(T−3)/2. At T+1 the odd rail is gone and a lone C₂ remains. Its Hom update creates a center of dimension c equal to the new source rank at T+2. The completing rectangle deposited in that same step is perfect, so the next step is a square one-axis bank B_(c,c), not a rectangle. If a duplicate P_b is now pending it merges simultaneously with that square launch; its new abelian character cannot change the already-made square. For T=3 or 5 the source rank before square launch is c=3, giving the exceptional cocycle bank B_(3,3) whose ordinary successor is already complete, at T+4. For odd T≥7 at least one swap has entered by the central Hom update, so c≥4. The square takes one step for the second independent axis and one more for the flip, ending at T+5. The existing square argument applies in all dimensions c≥4: cocycle vanishing by transvections, normalizer of L_c² by its two simple factors, and after flip the perfect residual forces preservation of that same tensor normalizer. This proves completeness, not merely disappearance of the center. T=1 is the already calculated exceptional initial C₂³ case.

Each claimed delay is forced at its preceding rung by a nontrivial center, noninner linear action on the second leg, whole-factor exchange, or square tensor flip. As an independent finite check, a literal bank-update replay for T≤256 agreed with the closed law and the three-launch pattern. This is a fixed ordinary Aut timer for one family, not a machine-controlled halting encoding.
