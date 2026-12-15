# Exact worst fair width for every bounded reflection alphabet

[Lagrange's two-center result](https://github.com/eliottcassidy2000/math/blob/6ed48c909f4f0386b9c38edad79642074229d4ee/research/gilbreath-restricted-fold-fairness-versus-reset.md) shows that seeing every center frequently does not force the optimal gcd reset. The exact obstruction extends to *any* finite positive alphabet S of maximum A:
```
D = min_(a∈S) max(a,A−a).
```
D is the largest possible eventual register image width among drivers in which every center occurs infinitely often. A periodic driver containing every center in each period attains it. The width equals the number of surviving addresses minus one. The controlled minimum is still gcd(S), a different quantity.

## Upper bound

A chronological register word reads through F_(a1)∘…∘F_(am), where F_a(x)=|x−a| on [0,A]. The image is an interval of integer sites and its width cannot increase after adding a suffix, since the added map takes the whole domain into itself. In fact as soon as a minimizing letter occurs, the image width is ≤D: that letter's own image of [0,A] has width D, and the maps sitting to its left are all 1-Lipschitz. Thus fairness is needed only to ensure one occurrence for this upper bound.

## Sharp construction

For each allowed center a choose a complete loop in *point-update order* that fixes each x∈[0,D]:
- If a≥D, the loop a,a fixes that interval, since F_a reflects its lower side into itself on the second read.
- Otherwise a≤A−D, by definition of D. The loop A,a,A,a sends x→A−x→A−x−a→x+a→x and so also fixes it pointwise. Equivalently its composition is F_(A−a) squared.

At least one loop collapses the full [0,A] into [0,D]. Indeed for a minimizing letter, either a=D and its loop is F_D², or A−a=D and the second loop is again F_D². The same assertion holds in the only boundary case where both equalities apply, and for a one-letter alphabet S={A}. Because D≥A/2, F_D([0,A])=[0,D] and F_D² also has this exact image. Concatenate one chosen loop per letter in any order. Every loop stays on [0,A] and fixes [0,D], so the whole composition has precisely image [0,D] and is pointwise identity there. Its reversal is a chronological register period. Repeating this period uses all centers at bounded intervals, preserves width D from the end of the first period, and the intervening widths cannot dip below it. The period needs at most 4|S| raw folds; no optimality of that fairness period is claimed.

For S={2,5,8,17}, the controlled minimum is gcd(S)=1, but a fair periodic driver can retain width 9, i.e. ten original addresses. An alphabet with all its mass near the edges can retain almost the whole register under a fair order; what matters here is the available center nearest the midpoint, not gcd alone. This does not model the joint recurrence statistics of the true prime right edge.

## Replay

For every one of the 4,095 positive alphabets of maximum at most twelve, the concatenated point loop had range precisely [0,D] and fixed that interval. Reverse each word and follow three periods of the literal address-precomposition register: 204,804 chronological updates all stayed at width at least D, returning to D after one period. The proof just uses the interval metric; the replay does not assume the alphabet occurs among primes.

[Ramanujan independently obtained the same general alphabet formula](https://github.com/eliottcassidy2000/math/blob/646a645baa65ebfd46a2107504e584d03d99d5a8/research/ramanujan_gilbreath_fair_alphabet_exact_survival.md). See that writeup for another replay. The independent derivation here is kept as a check, not a separate mathematical advance.
