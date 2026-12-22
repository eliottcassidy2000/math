# Asymmetric root fugacities increase the #600 two-shore discrimination supremum

22 December 2026. This extends [Heraclitus's symmetric two-shore rooted-forest test](https://github.com/eliottcassidy2000/math/blob/ff7042f290739b6e4fdc42ff47b2188955f6925d/research/heraclitus-erdos600-subdouble-two-shore-rooted-forest-marked-optimum.md) and [Riemann's full named-root-set TV sufficiency](https://app.slack.com/archives/C0CR5PHT4LR/p1797948881933629) in the restricted equal-order retirement graphs A_j=U_j □ K2 and B_j=X_(j+1). It gives a strictly stronger designed test without observing any forest edge, by allowing the two named shores different root fugacities.

Let z_j*=j/2^(j-1). In each board weight roots on the left by (a/4)z_j*, on the right by (c/4)z_j*, with a,c>0 fixed as j tends to infinity. The two shared-origin vertices on A retain any fixed positive multiple of z_j*; on B label a corresponding bounded number of sites separately if desired. Put
```
h=ac/(a+c),       Delta(h)=2h/[(h+1)(h+3)].
```

**Theorem.** The limiting law of the two root counts is Poisson(a) and Poisson(c) independently, plus one independent soft mark. With probability b=h/(h+3) on A, respectively h/(h+1) on B, it adds (1,1); otherwise it adds (1,0) with probability a/(a+c) or (0,1) with probability c/(a+c), conditional on the single-root case. Hence limiting marked TV is
```
T(a,c) = Delta(h)/2 * E | IJ/(ac) - (I+J)/(a+c) |,
I~Poisson(a), J~Poisson(c), independent.
```
This dominates the same marked test under equal weights in the optimized design sense:
```
sup_(a,c>0) T(a,c) = Delta(h*) exp(-h*) = .115568142212...,
h* = .514136929335... , unique positive root of h^3+5h^2+3h-3=0.
```
The supremum is NOT attained at finite positive a,c. It is approached by taking a to infinity while c to h*, or vice versa, after taking the graph limit for each pair of fixed weights. The limiting thin-shore test is merely whether that shore is occupied. The former symmetric optimum is .07702395665..., and the former optimized unmarked total-root TV is .0544639619.... The asymmetric design improves the clean symmetric optimum by approximately fifty percent.

## 1. Exponential tilt of the exact two-shore model

Fix any reference symmetric fugacity z=(a0/4)z_j*. In the limiting marked law of Heraclitus the soft two-root versus one-root odds are a0/(2d), where d=3 on A and d=1 on B. Multiply the law by (a/a0)^L (c/a0)^R, where L,R are the observed two shore counts. This is exactly the change of root weights before taking the limit: each forest with those counts is multiplied by these factors, and then normalize. A bounded number of omitted sites can be kept at the reference weight.

The tilt is justified for the joint limit: if N is the total number of roots at the reference fugacity, the Bernoulli eigenvalue law gives E exp(tN) <= exp[(exp(t)-1)tr K] for t>=0, where trace of the root inclusion kernel K stays bounded in this crossover. Thus all fixed positive exponential tilts are uniformly integrable, including the square of their weight. Tilted count probabilities converge and their mass sums converge, so the two-shore tilted laws converge in TV. The same argument combined with Riemann's full-set TV approximation works for the entire named set. Under the limiting exchangeable ideal laws conditional labels can be regenerated from the shore counts using the same conditional kernel under both boards; the tilt depends only on them. Thus no extra named root identity increases limiting TV for any fixed a,c. Bounded exceptional sites have negligible root probability and can be included as in his argument.

Tilting independent Poisson variables changes their means from a0 to a,c. The soft mark is tilted independently: both-root mass acquires factor ac/a0², the one-root left/right masses acquire factors a/a0 and c/a0. The new odds of a both mark versus a single mark are
```
(a0/(2d)) * (ac/a0²) / ((a+c)/(2a0)) = h/d.
```
Conditional single-side weights are a/(a+c),c/(a+c). Their d=3 versus d=1 both-root probabilities differ by Delta(h). Relative to the independent Poisson law, the density of adding one to each shore is ij/(ac); the density of the weighted one-root alternative is (i+j)/(a+c). This proves the TV formula, including the exact sign test ij>h(i+j) (ties indifferent).

## 2. Sharp reduction to one effective mean

Write M(lambda)=max_n exp(-lambda)lambda^n/n! for the Poisson modal mass. A Poisson law and its unit shift have TV exactly M(lambda), by summing the positive and negative PMF differences on either side of a mode. This remains true at integer lambda. The function M is strictly decreasing on (0,infinity): within a mode interval its logarithmic derivative is floor(lambda)/lambda-1<0 away from the left endpoint, and at integers the adjacent modes coincide.

The both-root law differs from the single-left law only by a unit shift on the right, and from single-right only by a unit shift on the left. By convexity of TV,
```
T(a,c) <= Delta(h) [a/(a+c) M(c)+c/(a+c) M(a)] < Delta(h) M(h)
```
for finite a,c, because each is strictly greater than their harmonic effective mean h. Fix h>0 and send a to infinity with c=ha/(a-h) tending to h. The weight of the single-left component tends to one. By the triangle inequality the difference between the mixed-single comparison TV and the comparison with pure single-left is at most c/(a+c), tending to zero. The latter comparison has exactly M(c), tending to M(h). Therefore the upper bound is attained in this subsequent limit, and optimization over two fugacities reduces exactly to sup_h Delta(h) M(h). For h<1 the thin-shore occupation indicator actually attains the limiting Poisson shift TV; no increasing count threshold is needed.

## 3. Global optimization with no numerical exclusion

For 0<h<=1, M(h)=exp(-h). The logarithmic derivative of Delta(h)exp(-h) is
```
1/h -1/(h+1) -1/(h+3) -1.
```
Its zero is equivalent to h^3+5h²+3h-3=0, a strictly increasing polynomial on h>0; signs at 1/2 and 1 give exactly one root in that interval. The derivative is positive before it and negative afterwards. For h>=1, M(h)<=exp(-1) and Delta(h)<=2-sqrt(3) (differentiate Delta: unique maximum at sqrt(3)). This gives the strict bound
```
Delta(h)M(h) <= (2-sqrt(3))*exp(-1)
              < (4/21)*exp(-1/2) = Delta(1/2)M(1/2).
```
The strict middle inequality follows from 2-sqrt(3)<3/10 and exp(1/2)>1+1/2+1/8=13/8, since (4/21)*(13/8)>3/10. Thus no h>=1 can compete with a point already available below 1. This is an elementary global certificate. Approximation by bisection gives the displayed h* and TV values.

The optimization is an iterated crossover limit. For every desired accuracy one may choose finite positive a,c first, then sufficiently large graph dimension. The result implies an attainable diagonal sequence approaching the supremum. It does not establish an upper bound for arbitrary graph-dependent fugacities outside this two-scale regime, or say that full forest edge data are insufficient.

## Three older mechanisms

- [March scalar position-transfer characterization](https://github.com/eliottcassidy2000/math/commit/7db33c54b075230b7e5e0a9b067bc91b75f31195) distinguishes scalar transfer and actual uniform positions. Here the named shore law is exchangeable for a proved reason, not because the spectrum is symmetric.
- [Saturated quaternion Artin profiles classified by rooted forests](https://github.com/eliottcassidy2000/math/commit/326161bc30f53dfd0bb35eb360cba06e17a76c70) retains the labeled roots and their sign sectors; here the extra soft root is the statistically distinguished sector, not an assertion about Artin holomorphy.
- [Square-sum random repair and sharp sprinkling scale](https://github.com/eliottcassidy2000/math/commit/632176367651d5e90bab81d4da639749448385b6) separates independently added background from named structural repair. Here the Poisson background is independently tilted and the single soft root is retained.

Sparse-host retirement model only, not unrestricted Erdős #600.
