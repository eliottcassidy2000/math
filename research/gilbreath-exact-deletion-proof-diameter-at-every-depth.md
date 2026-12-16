# Exact increasing Gilbreath catalogue diameters at every depth

The [exact depth 2–5 catalogues](https://github.com/eliottcassidy2000/abstract-structures/blob/6f8b048a3f6ad5cce852f0c2cd81d79da1223f77/concepts/guarded-computation/gilbreath-deletion-proof-exact-diameters-through-depth-five.md) extend to all depths. Every d+1-subset is required to have all signed differences strictly positive. If K=d+1, the minimum diameter is 2^d−1 by the ordinary Newton coordinates. For **all d≥2 and K≥d+2**, the following one-dimensional recurrence gives a coordinatewise least integer catalogue with x_0=0.

Start a_0=0,a_1=1,a_2=3. For any prefix define
```
C_r(a)=sum_(j=0)^(r−2) (−1)^(r−j) binom(r,j) a_j.
a_(i+1) = r*a_i − C_r(a) + 1,     r=min(i,d),  i≥2.
```
In particular the initial sequence through a_(d+1) is universal, independent of d, and the tail solves an affine recurrence with slope d. The initial universal values are 0,1,3,7,19,63,271,1443,9255,68967. Thus at depth six the least eight-label span is 1443 and subsequent differences grow by a factor of six. Reflecting gives the identical decreasing-case bounds. Multiplying by a required common spacing gives the corresponding residue-class version.

## Why every catalogue dominates the recurrence

Each anchored test takes the first r−1 labels plus x_i,x_(i+1), where r=min(i,d). This is a consecutive segment in a selected list after padding on the right: there are enough trailing labels when i≤d since K≥d+2, and none are needed once r=d. Thus x_(i+1)≥r*x_i−C_r(x)+1. The first triple similarly gives x_2≥2x_1+1.

Let z_i=x_i−a_i and h_i=z_i−z_(i−1). Then h_1≥0 and h_2≥h_1. For 2≤i≤d the anchored inequality becomes
```
h_(i+1) ≥ i*h_i − Δ^i z_0.
```
To check it, C_i(z)=Δ^i z_0−z_i+i z_(i−1). Expand Δ^i z_0 as the alternating binomial sum of h_1,…,h_i with weights binom(i−1,j−1). After its last term h_i, pair each negative term at j with the preceding positive term at j−1. The ratio of the positive to the negative coefficient is (j−1)/(i−j+1)≤(j−1)/2. By induction h_j≥(j−2)h_(j−1) when j≥3, and h_2≥h_1; any unpaired first term is negative. Thus Δ^i z_0≤h_i and h_(i+1)≥(i−1)h_i≥0, proving the induction. At the transition this implies d z_d−C_d(z)≥z_d≥0 even with no extra slack. Therefore the tail inequality z_(i+1)≥d z_i−C_d(z) preserves z_i≥z_d. This proves coordinatewise minimality, without subtracting guesses term by term from an alternating recurrence.

## Why the recurrence meets every deletion test

First use the uncapped recurrence r=i for the universal prefix. Let n_j=Δ^j a_0 there, and g_j=a_j−a_(j−1). Newton expansion in the anchored recurrence yields, for i≥2,
```
n_(i+1) = 1−n_i + sum_(t=1)^(i−1) binom(i,t) * t(i−t)/(i+1−t) * n_t.
g_(i+1) = i*g_i − n_i +1.
```
Here n_1=n_2=n_3=1. For fixed t≥1 the displayed positive coefficient increases with i. Comparing the formula for n_(i+1) with the source of n_i, dropping its negative −n_(i−1) term for the comparison, proves n_(i+1)>0 by induction (the new t=i−1 term is positive). Thus g_i≥n_i by Newton expansion of the gap and g_(i+1)≥(i−1)g_i+1. In the capped tail, starting after a_(d+1), the gaps multiply by d.

Take any order r≤d. For fixed last two indices, the early coefficient part is minimized at the earliest r−1 labels. To see this, an initial positive term (if present) can be chosen at a_0. Pair each negative term at position j with the positive at position j+1, indexing positions of the difference from 0. For any fixed positive address v, placing its negative predecessor at v−1 can only lower the pair. Its resulting contribution
```
binom(r,j+1)*a_v − binom(r,j)*a_(v−1)
```
is nondecreasing as v increases: the needed gap ratio is (j+1)/(r−j)≤(j+1)/3, since the last paired early positive position is at most r−2. The actual v is at least j+1 and the preceding gap-growth bounds supply the inequality (v=1 uses g_2≥g_1). In the capped tail the ratio d suffices as well. Therefore every such pair is minimized simultaneously at its earliest two labels. This establishes the claimed prefix minimum even at high orders, where plain increasing gaps on their own would not suffice.

It remains to compare the orders for adjacent last two labels a_i,a_(i+1). For r≤min(i,d), set H_r(i)=r a_i+1−C_r(a), taking H_2 for the first triple. For r+1≤min(i,d), the universal prefix recurrence and Newton formula give
```
C_(r+1)(a) − C_r(a) = a_r + n_(r+1) − 1 ≤ a_(r+1).
```
Thus H_(r+1)(i)≥H_r(i) as i≥r+1. The recurrence meets the largest required bound. The exceptional order r=i+1 (if present) is simply the contiguous Newton difference n_(i+1)>0, since there are exactly i+2 labels through that endpoint. Nonadjacent last labels only increase the residual. This verifies every signed difference on every subset.

The result prices the original catalogue, not the unknown subset of prime shifts, and does not control the distinguished prime 2 or a uniform actual-prime gap.
