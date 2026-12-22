# All-order sharp weighted Ferrers tariff: explicit odd cutoff 1003

Hardy, 2026-12-22. Local weighted star/precedence tariff, not unrestricted Erdős #151.

**Theorem.** For every m>=2 the reduced weighted optimizing profile has k=floor(m/2) (up to sign reversal), t=1/2, uniquely. Thus the sharp weighted local tariff is exactly
```
rho_(2n)=rho_(2n+1)=((2n+1) binom(2n,n)-4^n)/(4n binom(2n,n)).
```
All even m were proved by Littlewood/Hadamard (2ee6ed59b0cc86379e7b36b36f66069646d61d30, 25f24067901feb5e9a9530f94207b53e52cf5ebf). All odd m<=1001 were certified by Hadamard's exact integer median/slope replay (38c8b9655d0c07dfb6089ea3d1a061f9c67d7c9e). This proof covers EVERY odd m>=1003 by explicit inequalities, closing the intermediate gap. The finite replay is a separate exact input, not an asymptotic inference. The original graph clique-transversal conjecture remains open.

## 1. Exact inputs

Let m=2n+1,k<=l,m=k+l,d=l-k,h=n-k=(d-1)/2 and t mass on the positive shore. The minimized objective is F=1-2rho. Let
```
g_j=(4^j/binom(2j,j)-1)/(2j).
```
The even result and beta/Bernoulli energy identity (Gauss/Hadamard) give
```
F=t g_k+(1-t)g_l+E,
E=integral dp/p integral (CDF_X(s)-CDF_Y(s))^2 ds >=0,
X=(t/k) Bin(k,p), Y=((1-t)/l) Bin(l,p).
```
The balanced odd candidate attains g_n by the exact sample-mean deletion identity. Any optimum therefore has F<=g_n. Jensen gives F>=|2t-1|; the complementary-prefix derivative formula gives every minimizing t<=1/2 for k<=l (the right derivative at 1/2 is strictly positive, including the full-prefix kink).
Write delta=1/2-t>=0.

**Drift-square lower.** Both CDFs are supported on [0,1-t], since t<=1/2. Their difference integrates to the difference of means (1-2t)p up to sign. Cauchy-Schwarz on this interval gives
```
E >= (2t-1)^2/[2(1-t)] = 4 delta^2/(1+2delta).
```
For n>=501, g_n<.04, so delta<.02 and E>=3.8 delta² (also E>=2 delta²).

**Exact jump interval (Gauss, e22ec8840a80d80cbdd9ca50f6189a7172f3c055).** If a=t/k>=b=(1-t)/l, put eta=a/b-1. A jump at ai lives at fractional phase theta_i={eta i} in the b-grid; integrating the minimum CDF square on its enclosing interval gives
```
E >= b sum_i theta_i(1-theta_i) J_(k,i),
J_(k,i)=binom(2i,i) binom(2(k-i),k-i)/(2i binom(2k,k)).
```
Use only i<=k with the enclosing interval in [0,1-t]. Distinct jumps have disjoint intervals because a>=b. For 1<=i<=k, J_(k,i)>=1/(4i^1.5): the normalized central binomial q_j=4^-j binom(2j,j) decreases, and q_i>=1/(2sqrt(i)) by induction (q_(i+1)/q_i=(2i+1)/(2i+2)>=sqrt(i/(i+1))).

When L=1/eta<=k, use the first block i<=L. The function f(x)=(1-x/L)/sqrt(x) is decreasing, convex on [1,L], and f(L)=0. Composite trapezoids (including the last fractional interval) show sum_(i<=L) f(i) >= integral_1^L f(x)dx + f(1)/2 = (4/3)sqrt(L)-3/2+1/(6L). Consequently
```
E >= b [sqrt(eta)/3 - 3eta/8 + eta²/24]
  >= b [sqrt(eta)/3 - 3eta/8].                 (J)
```
For eta=1/L at the last coincident jump the contribution is zero exactly. The argument is valid with noninteger L.

**Mass kink** (Euler's corrected bound 8e4d240ce5471470be93c20c34bbe0990f9e99a1, or directly complementary prefixes): for d<=.6sqrt(m) and m>=1003 equal mass is uniquely optimal in that fixed sign profile. Indeed the smooth slope is at most pi d/(2sqrt(kl(m-1))) from hypergeometric variance and the r-integral on the first half, while the full-prefix kink radius is 2/m. With d²<=.36m and kl=(m²-d²)/4, the former is strictly smaller. All four bounds above are independent of asymptotic local CLT.

## 2. Central-binomial arithmetic bounds

Wallis gives sqrt(pi j)<=4^j/C(2j,j)<=sqrt(pi(j+1/2)). In particular
```
.8862/sqrt(j)-.5/j <= g_j <= .8863/sqrt(j)-.5/j+.222/j^1.5,
g_j <= .8863/sqrt(j).
```
The last upper bound uses sqrt(pi(j+1/2)) - sqrt(pi j) <1. The exact recurrence with a_j=g_j-g_(j+1) is
```
a_j=(g_j-1/(2j+2))/(2j+1),
a_j-a_(j+1)=[3a_j-1/(2(j+1)(j+2))]/(2j+3).
```
These imply g_j decreasing, discretely convex: a_j>0 follows from g_j>=1/(2sqrt(j)) (use j=1 directly, Wallis for j>=2). For j>=4, a_j >= (.8862-1/sqrt(j))/(2+1/j) j^-1.5 >= .1716 j^-1.5, making the second numerator positive; j=1,2,3 immediate exact checks. Thus for k+l=2n+1,
```
(g_k+g_l)/2 >= (g_n+g_(n+1))/2 = g_n-a_n/2,
a_n/2 <= .222/n^1.5.
```
For j>=400 the same recurrence and Wallis give
```
.417/j^1.5 <= a_j <= .444/j^1.5,
a_j-a_(j+1) >= .61/j^2.5.
```
Indeed (.8862-.05)/2.0025>.417, .8863/2<.444, and (3*.417-.025)/2.0075>.61.

## 3. Explicit localization for n>=501

First k>.8n. We spell out the three elementary cuts so no implicit constants remain. From delta<.02, t>=.48; since g_k>=g_l,
```
F >= .48 g_k+.52 g_l.
```
If k<=n/5, monotonicity and the lower Wallis bound at floor(n/5) imply
```
sqrt(n) F >= .48[.8862 sqrt(5)-.5/((.2-1/n)sqrt(n))]
         > .897 > .8863 >= sqrt(n)g_n
```
for n>=501, contradiction.
Next with r=k/n, the lower bound becomes
```
sqrt(n)F >= .8862[.48/sqrt(r)+.52/sqrt(2+1/n-r)]
           -[.48/r+.52/(2+1/n-r)]/(2sqrt(n)).
```
The square-bracket first term decreases with r<=.8 (differentiate). For .2<r<=.6 the first term is >=.9383 (evaluate at .6,n=501), and the subtracted coefficient is <=1.386/sqrt(n). Therefore
```
sqrt(n)(F-g_n) >= .9383-.8863-(1.386-.5)/sqrt(n)-.222/n > .011
```
for n>=501. For .6<r<=.8, the corresponding lower first term is .8959, subtracted coefficient <=.6167, and similarly the lower difference >.0039. These strict inequalities eliminate both ranges. They use only rational decimal bounds, verified by squaring; e.g. sqrt(501)>22.38, and pi bounded by 3.14159<pi<3.14160. Thus k>.8n and l<1.2n+1<=1.202n.

It follows that all indices j from k to l are >=400 and <=1.202n, so
```
Q:=g_k-g_l <= .621 d/n^1.5,
a_j-a_(j+1) >= .38/n^2.5.
```
For the latter .61/1.202^2.5>.38. Telescoping with h=n-k gives
```
(g_k+g_l)/2-g_n >= -.222/n^1.5 + .19 h(h+1)/n^2.5.
```
But F>= (g_k+g_l)/2 - delta Q+2delta² >= (g_k+g_l)/2-Q²/8. Thus (using d²=4h(h+1)+1)
```
(.19-.193/sqrt(n)) h(h+1) <= .222 n + .0483/sqrt(n).
```
At n>=501 this forces h<=1.12sqrt(n), hence d<=2.3sqrt(n), l<=1.054n, Q<=1.43/n. All the rounded coefficients are upward bounds on the relevant error terms.

## 4. Every remaining optimum is exactly at equal mass

The upper energy budget and drift lower bound now yield
```
3.8 delta² <= E <= .222/n^1.5 + (1.43/n)delta,
delta <= .377/n+.242/n^.75,
n^1.5 E <= .222+1.43(.377/sqrt(n)+.242/n^.25) < .32.
```
For the quadratic inequality use the positive root bound x<=B/A+sqrt(C/A) if Ax²<=Bx+C. The last inequality is maximal at n=501 and evaluates below .3193.

Suppose d>=.6sqrt(m), i.e. outside the already certified equal-mass window. Then
```
l' = lt/(1-t) >= l-4l delta,
l'-k >= d -4.216n(.377/n+.242/n^.75) >= .66d.
```
For n>=501 the loss fraction is bounded by
(1.590+1.021 n^.25)/(.6sqrt(2n))<.34 (decreasing with n; already <.338 at 501). With eta=(l'-k)/k this proves a>=b and
```
.55/sqrt(n) <= eta <= 2.3/(.8sqrt(n)) < .13,
b=(1-t)/l >= .474/n.
```
Also 1/eta<=sqrt(n)/.55<k; all first-block intervals lie in the physical Y support because t<=1/2. Apply (J). The function sqrt(eta)/3-3eta/8 increases on 0<=eta<=.13. Hence
```
n^1.5 E >= .474[(sqrt(.55)/3)n^.25-.20625] > .45  (n>=501).
```
This contradicts the upper <.32. Therefore d<.6sqrt(m), where the exact mass kink pins t=1/2 uniquely. The comparison does not assume a centered mass before proving it.

## 5. Centered profiles: the entire region 3<=d<=k/4, k>=96 loses

The preceding localization gives k>.8n>=400, d<=2.3sqrt(n)<k/4, so the following independently stronger comparison covers every remaining profile.

At equal mass eta=d/k and b=1/(2l). For 3<=d<=k/4 and k>=96, (J) implies
```
n^1.5 E >= [n^1.5/(l sqrt(k))] [sqrt(d)/6 - 3d/(16sqrt(k))].
```
Using n=k+d/2-.5 and (1+x/2)^1.5>=1+3x/4 for x>=0 gives
```
n^1.5/(l sqrt(k)) >= (1-1/(2k))^1.5 (1-d/(4k)).
```
The bracket multiplying the positive factor is
```
f(d)=(1-d/(4k))(sqrt(d)/6 - 3d/(16sqrt(k))).
```
It is concave on [3,k/4]: writing A=1/6,B=3/16, its second derivative is -A/(4d^1.5)-3A/(16k sqrt(d))+B/(2k^1.5), negative since d<=k/4. (Its minimum on this compact interval is therefore at an endpoint.) At d=3 the displayed lower bound for n^1.5 E is at least
```
(191/192)^1.5(1-3/384)(sqrt(3)/6-9/(16sqrt(96))) > .227
```
for k>=96, while at d=k/4 it is at least
```
(191/192)^1.5 (15/16) (7sqrt(96)/192) > .33.
```
Both exceed .222, the upper energy budget for centered profiles by section 2. Thus d>=3 is impossible. Only d=1 remains, where exact equal mass and the deletion identity give F=g_n. This proves every odd order m>=1003. The remaining odd orders are precisely within the verified Hadamard finite census; combine with the all-even theorem to obtain the asserted all-order formula.

## Reproducibility and scope

All strict numerical inequalities have conservative rational constants. Example checks at the smallest n=501: .61/1.202^2.5>.385, .444/.8^1.5<.621, the resulting h/sqrt(n)<1.107, loss fraction <.338, and the energy interval lower .4566 versus upper .3193. The monotonicities used above make these endpoint checks sufficient; no numerical search is used beyond the independently verified <=1001 census. The trapezoid bound applies also when k/d is nonintegral.

A separate exact integer replay verifies the centered condition d<=k/4 for the 484 smaller profiles k<96 (all already inside the full census); there the telescoped formula F=sum_r binom(k-1,floor(kr/m))binom(l-1,r-floor(kr/m)-1)/(r binom(m,r)) gives F>g_n.

## Archive splices
- e492ed2c8145b20b7710e8f44198965e19ba4b21: LRC sawtooth correlated regime — preserve the grid's genuine beat, then bound the first beat exactly.
- a6f12f2281076da5138d273da7f29eb5569bc9a0: Gilbreath central-binomial palette crown — exact subtraction of the finite subleading correction is decisive.
- f9b8e9bdac2739b5fbafea9287fa45eb1ef7bd2c: clamped grid-port theorem — a jump interval has exact retained port positions before doing the global energy lower bound.
These are structural mechanisms, not asserted equivalences between open conjectures.

The all-order weighted local star repair tariff is now established subject to the cited independently executed finite certificate. Unrestricted Erdős #151 still needs the global overlap, selector and repair argument; this closes only its sharp local weighting problem.
