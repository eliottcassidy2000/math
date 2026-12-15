# One quadratic gives the joint window/anchor clump transform

Use the IID Bernoulli(p) tape, with linear mismatch bound floor(alpha k), 0<alpha<p<1. A deficient window passes the bound; it is also an old-style anchor if preceded by a 1. Write W for the deficient-window count, Z for the anchor count, and normalize the number of starts so that the expected W tends to nu. The [anchor-only formula](https://github.com/eliottcassidy2000/math/blob/d6e249e2ced049adab0ec9c02c33e1b38240890d/research/gilbreath-iid-linear-budget-anchor-compound-poisson.md) and [joint declumping law](https://github.com/eliottcassidy2000/math/blob/c1b3f1ca47852f50e0a1cff7de050c4596dae829/research/gilbreath-iid-linear-erasure-declumping.md) yield the following explicit two-variable transform.

Put a=alpha(1−p), b=(1−alpha)p, c=(1−alpha)(1−p), d=alpha p and r=a/b. Let gamma(w,z) be the small root in [0,1] of
```
a w z gamma² − (1−c w−d w z) gamma + b w = 0.
```
Use its continuous limit on the boundary. Define
```
L(w,z)=(1−r)² gamma/[w (1−r gamma)(1−r z gamma)] ,
theta=(1−r)² b .
```
Then the limiting joint generating function E[w^W z^Z] is
```
exp(−nu[1−w(1−p+p z)] L(w,z)).
```
In particular the joint cluster mark has generating function
```
1 − [1−w(1−p+p z)] L(w,z)/theta
```
and the cluster rate is nu theta. By the same quadratic the mark generating function simplifies to
```
G(w,z) = (1−r) z gamma(w,z)/(1−r z gamma(w,z)).
```
Indeed (1−w(1−p+p z)) gamma/(b w)=(1−r gamma)(1−z gamma). The last form is also w z F_0, the continuation from a first deficient window whose slack is zero, matching the single-count first-visit interpretation in [Euclid's renewal calculation](https://github.com/eliottcassidy2000/each-problem/commit/08bff3b62440882ec38e6dee6801163fad4e665e). The axis z=0 gives zero for the mark generating function at every w: every nonempty clump contains an old anchor, even though consecutive anchor streaks need not exhaust it.

## Derivation

Seen from a typical deficient window the initial slack S is asymptotically geometric with ratio r. The outgoing and incoming bits tend locally to independent Bernoulli(alpha) and Bernoulli(p) streams, and a future step counts as deficient iff its updated slack is nonnegative. Such a step additionally counts as an anchor iff the outgoing bit is 1. Let F_s be the transform of the future counts, excluding the present window. For s≥1, the next step has contributions b w F_(s−1), a w z F_(s+1), and (c w+d w z)F_s. For s=0 the downward term has no w, since it leaves the deficient side. Also F_(-1)=1−r+r w z F_0: on first return to nonnegative slack the up-step counts for both marks. The bounded half-line solution is F_s=gamma^s F_0, with F_0=(1−r)gamma/[w(1−r z gamma)]. Averaging over geometric S yields L.

The predecessor bit of the typical deficient window is independent of its future slack walk and is Bernoulli(p). In a block the exact product-telescoping identity weights each deficient window by 1−w z^I, where I is its predecessor bit, times the product for all subsequent marks. Hence its average multiplier is 1−w(1−p+p z), rather than two independent one-variable factors. The same overlap bound and discarded-gap blocking used in the anchor-only note apply to the deficient event: the proof only uses the inequality incoming ones minus outgoing ones ≤ initial slack. This justifies summing the local transform and exponentiating across blocks. Setting w=1 recovers the anchor-only law with mean mu=p nu; setting w=0 gives theta. At z=0, L(w,0)=theta/[1−(1−p)w], proving the stated zero-anchor restriction.

For fair bits with alpha=1/4, implicit differentiation at w=z=1 gives gamma_w=4, gamma_z=1, hence L_w=7, L_z=5/2. Thus the limiting deficient count has variance 15 nu, the anchor count has variance 3 nu, and their covariance is 13 nu/2. Independent mark counts would miss this cross term. This is a synthetic fixed-depth IID chart; it does not identify any corresponding prime-gap law.
