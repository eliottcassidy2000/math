# Sharp endpoint carousel rigidity from two marked vertices

2026-12-12. This closes the endpoint left by [the named-slot filter](https://app.slack.com/archives/C0CR5PHT4LR/p1797053299459529). For a balanced skew graphon A, |A|≤1, fix 0<|t|≤1 and set E=log R_car(t)−log R_A(t). Then
```
                 dist_L¹(A, uniform carousel pullbacks) ≤ C_t sqrt(E).
```
The exponent is sharp by [Euler's short-arc family](https://app.slack.com/archives/C0CR5PHT4LR/p1797053113057869) and [Hadamard's quadratic determinant loss](hadamard_carousel_determinant_deficit_stability_20261212.md). No polynomial inversion or operator-norm stability is needed for the upper bound. The sixth absolute moment and the saturation deficit suffice.

## 1. The sixth-moment gap controls a marked weighted ordering defect

Write S=1−Σ_ij |a_ij|² in probability-space notation (the double sum is the product-space integral), and G₆=2/15−tr|A|⁶. Both are nonnegative, and the [positive moment expansion](hadamard_carousel_hamilton_determinant_exact_20261212.md) gives S+G₆=O_t(E). Here 2/15 is the carousel sixth moment.

For descending functions f on [0,1] put V f(s)=∫₀^(1−s) f(u)du. The continuum form of [Fang–Huang's rearrangement](https://arxiv.org/html/2608.06238v1#S3) is (Af)* weakly majorized by V(f*), where star sorts absolute values. For completeness, switch input signs so f≥0, take a measured set of size q on which the output absolute sum is integrated, and place the output signs on it. Across the cut the contribution is at most q times the input mass outside. Inside the set symmetrizing gives half the pairwise absolute difference of the signed inputs. Sorting those inputs gives linear coefficients q−2u; sorting their magnitudes gives weights q−u on a segment of length q. Rearranging the two sets of coefficients puts q on the first 1−q portion and 1−u on the remaining portion. This is exactly the integral over [0,q] of V f*. Also V preserves weak majorization, since its prefix weights min(q,1−u) decrease with u. Weak majorization implies the squared L² bound by integrating the positive parts above each threshold.

Let `bhat_y=(|A²(·,y)|)*` and g(s)=1−s. The column inequality applied to A(·,y), bounded by one, gives bhat_y≺g, and then (A³(·,y))*≺V bhat_y≺V g. We have ||Vg||²=2/15. For `Dhat_y(q)=∫₀^q(g−bhat_y)` the difference Vg(s)−Vbhat_y(s) is Dhat_y(1−s)≥0. Thus
```
        ∫_y ∫₀¹ q Dhat_y(q)dq ≤ 2 G₆
```
because Vg(1−q)=q−q²/2≥q/2.

For a mark y switch using s_y(x)=sgn A(x,y), choosing either sign at zeros. Let B_y=s_y A s_y, let r_y be its row-sum function, and put b_y=|r_y|*, D_y(q)=∫₀^q(g−b_y). The rearrangement again gives D_y≥0, since b_y=(A s_y)*. Its L¹ difference from bhat_y is at most e_y=∫(1−|A(z,y)|)dz: before rearranging this follows directly by applying the bounded kernel to s_y−A(·,y), and rearrangement contracts L¹. The average of e_y is at most S. Consequently
```
       ∫_y J_y = O_t(E),      J_y := ∫₀¹ q D_y(q)dq .
```
By Markov we may call at least 7/8 of the marks good, with J_y≤C_t E. This goodness is independent of switching before marking; composing the switch at y with the switch at w gives exactly the switch at w, up to a global sign that cancels in the kernel. At zero entries choose the compatible sign, without affecting any bound.

## 2. One mark repairs everything except its two tips

Fix a good y, write B=B_y, and rank vertices by decreasing |r_y| with uniform tie-split rank u∈[0,1]. Let C be the transitive order that puts positive scores first in increasing u, then negative scores in decreasing u; zero score signs are arbitrary. For S_q={u≤q}, split it into positives and negatives of masses q₊,q₋. The integral of sgn(r_y) r_y over S_q splits across the cut and inside it. The cut cap is q(1−q); the internal cap is 2q₊q₋. Their sum is q−q²/2−(q₊−q₋)²/2. Therefore D_y(q) is at least
```
  ∫_(u_x≤q<u_z) |B(x,z)−C(x,z)|
       + 2∫_(x∈S_q⁺, z∈S_q⁻) [1−B(x,z)] .
```
In the cut term the intended orientation is exactly the sign of the higher absolute score, even for two negative vertices, because the negative half is reversed. Both displayed terms are nonnegative.

Fix q₀=1/64 and S₀=S_(q₀). Integrating the cut term against q gives the weight (u_z²−u_x²)/2 on each ordered inversion u_x<u_z. For pairs not both in S₀ this is at least (q₀/2)(u_z−u_x). Since independent uniform ranks have probability ≤2h of being within h, splitting at h=sqrt(E) proves
```
        ∫_(outside S₀×S₀) |B−C| = O_t(sqrt(E)).
```
The opposite-sign pairs *within* S₀ are also controlled, with O_t(E) error, by integrating the second term over q∈[1/2,3/4]. Only the two same-sign tip squares remain. In the C order, these tips occupy an initial and a final interval of total length q₀.

## 3. A second mark puts the tips safely in the middle

For C let p be its uniform transitive order coordinate. Pick a good w with p(w)∈[3/8,5/8] and ∫|B(w,z)−C(w,z)|dz=O_t(sqrt(E)). Such w exists because the middle interval has measure 1/4, lies outside S₀, the above outside error has integral O_t(sqrt(E)), and the bad marks have measure at most 1/8. Denote the signs of the w-columns of B and C by η and η₀. Their disagreement has measure O_t(sqrt(E)), as each wrong sign costs at least one unit of row error. The switched C kernel η₀ C η₀ is transitive in the order rotated at p(w). Both tips of the original C now land in the middle: its absolute row score on S₀ is at most 1/4+2q₀.

For any x the difference of absolute scores in η B η and η₀ C η₀ is at most R(x)+2·Pr(η≠η₀), where R(x)=∫|B(x,z)−C(x,z)|dz (enlarging the harmless constant is allowed). For x in S₀, all but O_t(sqrt(E)) have outside-tip row error ≤1/16, so R(x)≤1/16+2q₀. For small E their score in η B η is therefore smaller than 1/2. On the other hand ∫R≤2q₀²+O_t(sqrt(E)); the rotated C has absolute score ≥3/4 on a set of measure 1/4. All but at most 8∫R of that set have R≤1/8, giving absolute score >1/2 for a set of mass >q₀. It follows that every nonexceptional tip vertex lies outside the first q₀ of the w absolute-score rank.

Apply the one-mark outside estimate to w. The switched kernel η B η is within O_t(sqrt(E)) of its own transitive order on the two nonexceptional tip squares. On each individual tip η₀ is constant because w is in the middle of the original order, and deleting the η-disagreements costs only O_t(sqrt(E)). Thus the switches cancel inside each tip separately. Reorder each tip using the w transitive order and keep the original C order elsewhere. This changes no cross-tip or tip-to-outside comparison. The resulting transitive kernel C' satisfies ||B−C'||₁=O_t(sqrt(E)).

## 4. Restore balance without paying a second square root

Undo the y switch. We have A within δ=O_t(sqrt(E)) of a switched transitive kernel W=s_x s_z sgn(p_z−p_x), with p uniform. As in the [carousel norm repair](kaczynski_carousel_norm_stability_and_even_matching_extremizer_20261212.md), change the circular cut and flip the signs that wrap to take the sign mean to zero while preserving W. Let M(u)=∫_(p≤u)s in this frame. The absolute row-sum integral of W is 2∫|M|, bounded by δ because A is balanced. Sending p to p+s M(p) makes the rank uniform conditional on either sign (these are just the two conditional CDFs). Its expected displacement is ∫|M|, and an order inversion between two independent original ranks has probability at most eight times that displacement. This gives a uniform carousel pullback at additional O(δ) L¹ distance. The result holds for large E by increasing the constant, so the endpoint is proved.

## Archive draws

- [Angular atom of the forest mark](https://github.com/eliottcassidy2000/math/commit/975e3765b9666847fb7cbce6c5ba4c498bff75f5): isolate the exceptional tip before moving the local frame.
- [Even-cycle detector bank](https://github.com/eliottcassidy2000/math/commit/eb4727044689202da5f8145d7a145f8ab5d0a2ae): use the majorized column powers, not a surrogate norm gap.
- [Square-sum prime ports and the continuation map](https://github.com/eliottcassidy2000/math/commit/4df77d2cc40792257ea2509b668f2478b7f935a4): retain a marked interface and repair each local piece without moving its already-correct cross comparisons.
