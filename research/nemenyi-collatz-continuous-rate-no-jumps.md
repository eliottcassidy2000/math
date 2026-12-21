# The continuous Collatz rate has no intercept jumps

The [two-sided certificates](https://github.com/eliottcassidy2000/math/blob/04067443812dd875d5c200882ef5f1cc93d5189f/research/weil-collatz-continuous-envelope-rate-two-sided-certificates.md) yield a simpler complete upper calculation if the starting height is optimized before taking a root. In particular **R(b) is continuous for every b>0**, including rational cutoffs and the critical intercept. The exact rate still need not be effectively distinguishable from the pure multiplier rate at equality.

Work in the raw scalar coordinate with children E(x)=x/2 and O(x)=(3x+1)/2. Kill at x≤b; let P_b average the surviving children. Fix q equal to the coefficient-moment minimizer, and write f(x)=x^q on the live region. Define
```
U_t(b) = sup_{x>b} P_b^t f(x) / f(x).
```
Then U_t is continuous, and
```
R(b) = inf_{t≥1} U_t(b)^(1/t).
```
The infimum can instead use t=1,2,4,8,…; this decreasing sequence of continuous upper bounds converges **uniformly on every compact interval of positive b**.

## Finite computation and continuity

Each word w has endpoint m_w x+z_w and a survival threshold c_w(b). This threshold is the maximum of b and the finitely many affine functions (b−z_v)/m_v for nonempty prefixes v. Here m_v>0 and z_v≥0 are independent of b. Its normalized contribution when live is (m_w+z_w/x)^q; it decreases with x. Thus the supremum is the largest of the right limits at the finitely many c_w(b), including b. At any such right limit include **every** term whose threshold is at most that height. For rational b all those heights are rational, so the finite upper bound uses just powers of explicit positive rationals.

For upper semicontinuity, take b_n→b and a maximizing threshold at each b_n. By passing to a subsequence the same threshold label wins, and the set S of terms counted at it is constant. At the limit, the threshold is finite and positive and every inequality c_w(b_n)≤c_selected(b_n) for w in S passes to the limit. The true right limit at b can only add more nonnegative terms. For lower semicontinuity, select a height just to the right of a maximizing threshold at b, where the normalized value is arbitrarily close to U_t(b). All the finitely many surviving words at this height have a strict survival margin and remain live at nearby b'. (The chosen height is still above b'.) Thus U_t is continuous even when arbitrarily many cutoffs collide.

## Taking the rate

Positivity gives U_(m+n)≤U_m U_n. From any fixed live start, f is bounded below on survivors, so R≤inf U_t^(1/t).

For the converse take any s>R(b), with s<1. In Weil's proof the discounted resolvent H=Σ s^(−j)P_b^j f satisfies f≤H, P_b H≤sH, and H/f tends to the finite constant 1/(1−ρ/s) at infinity. On each bounded live interval H is uniformly bounded and f is bounded below by b^q, so H≤C f globally. Thus P_b^t f≤C s^t f, proving inf U_t^(1/t)≤s. Let s decrease to R(b). If R=1, the same converse follows from subexponential growth of the un-killed q-moment: concavity gives P_b f≤ρ f+C, which iterates to a uniform bound divided by f. In the usual range R<1 the resolvent already does all the work.

It follows that R is upper semicontinuous as an infimum of continuous one-block upper estimates. It is lower semicontinuous as the supremum of the normalized finite-word lower counts from b: each counted word is defined by finitely many strict inequalities and persists locally. So the upper and lower statements fit at every intercept, not just outside a countable set. Submultiplicativity makes the dyadic-block upper estimates decrease; Dini's theorem gives their uniform convergence to R on compact intervals. This is a rate result in the continuous fair-parity model, not an individual Collatz descent certificate.
