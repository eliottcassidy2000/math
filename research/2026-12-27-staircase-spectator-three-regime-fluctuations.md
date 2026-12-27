# Three spectator regimes and the Gaussian fluctuation at the saturation crossover

2026-12-27. Weighted triangle packings of the labeled reversed-pair staircase with h central spectator vertices. This extends the labeled component law, not the unrestricted Hamilton count.

## Exact random model

The bivariate generating function for the component decomposition is
```
 exp[u+v+(x+y)u^2/2+xy u^3/6+zuv].
```
Give triangles using the two pair shores weights x,y and using one central spectator weight z, all fixed positive. The components are singleton pair, singleton spectator, two-pair block, three-pair block, and pair-spectator block. For a total of k pair labels and h spectator labels, choose the positive saddle r,v satisfying
```
 P=r+(x+y)r^2+xy r^3/2,
 k=P+zrv, h=v+zrv.
```
The unique r>0 has v=h-k+P>0, because k=P+zr(P+h-k) increases strictly on that domain from a value <k to infinity. Equivalently h=v(1+zr). Let independent Poissons S,D_x,D_y,T,V,B have respective means
```
 s=r, d_x=x r^2/2, d_y=y r^2/2, t=xy r^3/6,
 v, b=zrv.
```
Put D=D_x+D_y, d=d_x+d_y. The exact weighted law conditions on
```
 S+2D+3T+B=k,  V+B=h.
```
For each dimer component there is one triangle, for a triple two, and a mixed component one. If W=k-number of triangles, the constraints give
```
 W=S+D+T = (k-h+2S+D+V)/3.
```
Write w=s+d+t for its finite saddle center. Centering at the limiting first term alone can miss corrections larger than the fluctuation.

## 1. Crossover h=k+delta k^(3/4)+o(k^(3/4))

Let c be the unique positive solution with v0>0 of
```
 t0=xy c^3/6,  v0=delta+3t0=1/(zc).
```
The saddle has r/k^(1/4)->c, v/k^(3/4)->v0, t/k^(3/4)->t0, b/k->1. This follows by squeezing the monotone saddle equation at trial r=c' k^(1/4); the limit is z c'(delta+xy c'^3/2). The crossover law gives W/k^(3/4)->t0. The new fluctuation theorem is
```
 (W-w)/k^(3/8) => N(0, t0 v0/(v0+9t0)),
 Var(W) ~ (t0 v0/(v0+9t0)) k^(3/4).
```
At balance delta=0, v0=3t0 and the variance coefficient is t0/4, not t0. In particular treating the dominant triples as independent Poissons overestimates the variance by a factor four. The smaller singleton and named dimer counts, each centered/scaled by its own Poisson mean and standard deviation, converge jointly to independent standard normals independent of the displayed W limit.

Proof: under the product law on S,D_x,D_y,T, the conditional density is proportional to
```
 p_v(h-k+S+2D+3T) p_b(k-S-2D-3T),
```
where p_m is the Poisson(m) mass and is zero outside nonnegative integers. On every bounded joint standardized compact set, put G=(T-t)/sqrt(t). The required V is v+3sqrt(t)G+o(k^(3/8)), since fluctuation scales of S,D are k^(1/8),k^(1/4). The required B differs from b by O(k^(3/8))=o(sqrt(b)). Stirling's local Poisson estimate yields uniformly on these compact sets
```
 2 pi sqrt(v b) times the product of masses
     = exp[-9t0 G^2/(2v0)]+o(1).
```
Every Poisson mass is at most a fixed constant divided by the square root of its large mean; thus the rescaled density is bounded globally. The unconditioned joint standardized variables converge to independent standard normals. Boundedness and tightness give the exact conditioning probability asymptotic
```
 Pr(A) ~ 1/[2 pi sqrt(b(v+9t))].
```
The conditional limiting G density is its normal density tilted by exp[-9t0 G^2/(2v0)]; variance v0/(v0+9t0). The other standardized variables are unchanged and independent. The normalized conditional density is uniformly bounded, so the bounded fourth moments of standardized Poissons also give second moment convergence. W-w is T-t plus fluctuations negligible on the k^(3/8) scale. This proves the stated limit, including the claimed variance and centering.

This argument uses a **soft Gaussian projection**, not a hard elimination of a low-dimensional component. The spectator constraint projects out part of the trimer fluctuation because their two intensities have the same order. At the mean level the two constraints permit noncentral and spectator vacancies of order k^(3/4); at the fluctuation level their exact matching matters.

## 2. Under-supplied spectators h/k -> alpha in (0,1)

Let c=(2(1-alpha)/(xy))^(1/3). Then
```
 r~c k^(1/3), t~(1-alpha)k/3, b~alpha k,
 v~alpha k^(2/3)/(zc), d~(x+y)c^2 k^(2/3)/2.
```
Proof: h=v(1+zr); since h/k->alpha>0, a bounded r would make k-h=P-v negative for large k, contradiction. Hence v=o(k), P/k->1-alpha, so the cubic determines r.

Use S,D_x,D_y,V as the free Poissons, determining B=h-V and T=(k-h+V-S-2D)/3. On compact standardized sets the B,T targets differ from their means by O(k^(1/3))=o(sqrt(k)). They have masses asymptotic to the central masses, provided the congruence V-S-2D=k? more precisely k-h+V-S-2D=0 mod3 holds. That congruence is asymptotically uniform and independent of the standardized limits. To see this, for each nontrivial cube root of unity omega and any fixed real vector of Fourier frequencies for the standardized variables, the twisted characteristic function factors; the V factor has modulus exp[v(cos(2pi/3+O(v^(-1/2)))-1)], exponentially small. Root-of-unity inversion proves the assertion, including convergence in law conditional on the specified congruence. Uniform maximal Poisson masses as above yield the normalizer (1+o(1))/(6 pi sqrt(bt)), bounded density transfer, and convergence of fixed lower moments.

Consequently
```
 (W-w)/k^(1/3) => N(0, [alpha/(zc)+(x+y)c^2/2]/9),
 Var(W) ~ (v+d)/9.
```
The deficit from k has leading linear term (k-h)/3; the extra above this saturation floor has size k^(2/3), asymptotic (v+d)/3, since S is lower order. The exact maximum number of triangles is floor((2k+h)/3) here. This is a different central limit mechanism: large mixed and triple reservoirs absorb the constraints almost freely, up to a mod-three lattice test.

## 3. Over-supplied spectators h/k -> alpha>1

Here r->c=1/[z(alpha-1)], v~(alpha-1)k, b~k. From v=h-k+P>=h-k and zrv<=k we first get r=O(1); P bounded then fixes c. The free S,D_x,D_y,T have bounded means, converging to independent Poissons with their indicated parameter limits. Required V,B differ from their means by O(1) in any fixed finite box. Their local point probabilities factor into the central masses, and all rescaled masses are uniformly bounded. Hence the joint independent Poisson limit transfers, with all fixed moments. In particular
```
 W => Pois(c+(x+y)c^2/2+xy c^3/6).
```
There is no normal fluctuation here. A positive proportional over-supply makes the deficit tight; the balanced k^(3/4) law is not a universal spectator correction.

## 4. Numerical independent finite check

Compute the coefficients f_j of exp(s t+d t^2+t_mean t^3), with a marker counting its components. The recurrence is
```
 j f_j = s f_(j-1)+2d f_(j-2)+3t_mean f_(j-3).
```
Propagate log coefficients and the mean/variance of component count by the corresponding three-term mixture (add 1 for the new component). Then condition on the two physical label budgets by weighting f_j by p_v(h-k+j)p_b(k-j). This exact coefficient algorithm, evaluated in floating-point log-space, gives the following independent moment checks for x=y=z=1. Values are rounded, not a proof.

|k|h|mean W|variance W|variance / finite Gaussian regression|
|---:|---:|---:|---:|---:|
|1000|1000|64.750783|19.575223|1.000260|
|10000|10000|329.939395|94.189596|1.000029|
|100000|100000|1737.812651|473.467769|1.000003|
|100000|94377|3305.191242|449.874544|0.999982|
|100000|105623|613.318667|377.432978|0.999966|
|100000|50000|17744.036708|359.220756|1.000000|
|100000|200000|2.166357|2.166112|0.999970|

Here finite Gaussian regression is the numerical comparison
```
 w - (s+2d+3t)^2/(s+4d+9t+vb/(v+b)).
```
It retains subleading dimer and singleton variances. Its near-exact finite performance is an observation, not a claimed uniform error theorem. The simple leading crossover variance has slow convergence: at k=100000,h=k the variance divided by t v/(v+9t) is 1.25066; this does not contradict the limit because d/t is only of order k^(-1/4). For h=2k the limiting Poisson mean is 13/6.

## Sources and boundaries

The component census is the physical two-shore staircase: [staircase injection sum](https://github.com/eliottcassidy2000/each-problem/commit/f5728c13f14132afc3343788730a2635a945778b), [labeled staircase joint fluctuations with no spectators](https://github.com/eliottcassidy2000/each-problem/commit/728893be0c5a7adf665a8f5125b8e201c1362149). The corresponding physical three-fugacity EGF follows by adding a mixed pair-spectator labeled component of weight z. The conditioning proof reuses the bounded-density restriction method of the [actual score-histogram surprisal CLT](https://github.com/eliottcassidy2000/math/commit/213290ef7dc8402195644d10f284a9fca44e8ba6); unlike that setting this one has a fixed number of named component types, and the independent Poisson representation is exact.

This is a finite-model triangle packing fluctuation theorem. It does not estimate actual unrestricted Hamilton counts, and no ordinary Collatz or Gilbreath claim follows from the saddle.
