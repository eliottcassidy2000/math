# The winning forest contribution has a stationary record process

**Proved for the limiting lower-edge peel**, using [the recursive log-depth clock](https://github.com/eliottcassidy2000/math/commit/4da61f4369044a6db8a477b19815eb882c119009), [Euler's contribution exponent](https://app.slack.com/archives/C0CR5PHT4LR/p1797045440760549), and [Hadamard's two-record separation](https://github.com/eliottcassidy2000/math/commit/f54e937afe2da37ee6769185cb31a5290bea20af). This is a cutoff-time limit taken *after* the lower-edge conditioning limit, not a uniform finite-deficit peel.

## Scale all stopping boundaries together

In the marked peel, positive-depth sites have coordinates (r,b) with intensity k dr db/(r+b)^2 on 0<r<1, b>0; b is the excess of the contribution exponent. There is also the first atom at r=1. At cutoff ρ define the normalized record min b/ρ over sites with r≥ρ.

Take a deep starting cutoff ρ_0 and observe ρ=ρ_0 e^(−t), t in a bounded interval. Simultaneously scale r and b by ρ_0: the Poisson intensity is invariant. In the limit one obtains the stationary process
```
X_t = e^t min {b : (r,b) in Π, r≥e^(−t)},
Π has intensity k dr db/(r+b)^2 on r>0,b>0.
```
To see joint path convergence, use restriction of a single Π to r<1/ρ_0. For record values below a fixed bound b≤B the omitted region has intensity at most k Bρ_0. The rescaled initial atom can affect those records only if its original excess is ≤Bρ_0, a probability tending to zero. A finite B covers all times in the bounded interval with probability tending to one as B increases, since the time-zero minimum is almost surely finite and the subsequent unscaled record can only decrease. This couples the paths, not just single cutoffs.

The marginal tail is Lomax: Pr(X_t>x)=(1+x)^(-k). The exact two-time void calculation gives, for x,y≥0, u≥0 and θ=e^(−u),
```
Pr(X_0>x,X_u>y)
 = [(1+θ y)/((1+y)(1+max(x,θ y)))]^k.
```
The first factor comes from newly exposed r in [θ,1), the maximum from the region shared by both cutoffs.

## Forward growth, reverse jumps, and an exact discrete sampler

Use Y=log(1+X), whose stationary density is k exp(−ky). The forward dynamics in Y grows at speed 1−e^(−y) and jumps down to z<y at rate density k e^(−z)dz. In X coordinates this follows from revealing the next thinner r-strip: normalized new candidate values have rate density k dx/(1+x)^2, and only a value below the current record matters. Stationary flux reversal shows the reverse Y dynamics has drift −(1−e^(−y)), jumps at rate e^(−y), and each jump *adds* an independent Exp(k) value. Indeed the reversed transition density is k e^(−y) e^(−k(z−y)) dz for z>y.

At a typical forward jump (the stationary jump-Palm law), the post-jump height Z and the drop D are independent Exp(k+1) and Exp(k), respectively: the joint flux is proportional to exp(−(k+1)Z−k D). The mean rate of jumps is therefore k/(k+1), also obtained by integrating the forward rate k(1−e^(−Y)) against stationarity.

A reverse exact sampler is available at jump times. Let S=1/(1+X) just after a reverse jump. Draw U uniform on (0,1) and V~Beta(k,1), independently of one another and of the past. The next gap T and next post-jump S' are given by
```
exp(T) = (1+X)/U − X,      S' = V(1−U+US).
```
Between reverse jumps X drifts as X exp(−t), so the no-jump probability is (1+X)/(exp(t)+X); inversion gives the first equality. The pre-jump inverse coordinate is 1−U+US and the independent Exp(k) jump multiplies it by V. This gives a contracting random affine recursion for the embedded record chain, though the gap sequence need not be declared independent.

## A sharp transition in the tail of a record gap

Let T now mean a typical *forward* inter-record gap. Starting just after a forward jump, the no-jump probability given X=x is ((1+x)/(1+x e^u))^k, by integrating the forward rate along deterministic growth. Palm post-jump X has density (k+1)(1+x)^(-k−2). Therefore
```
Pr(T>u) = (k+1) ∫_0^∞ (1+x)^(-2) (1+x e^u)^(-k) dx.
```
This yields:
```
0<k<1:  Pr(T>u) ~ (k+1) Γ(1−k)Γ(1+k) e^(−ku).
k=1:    Pr(T>u) ~ 2u e^(−u).
k>1:    Pr(T>u) ~ ((k+1)/(k−1)) e^(−u).
```
For k<1, multiply by e^(ku) and use the integrable bound x^(−k)/(1+x)^2. For k>1 substitute x=e^(−u)t and use domination by (1+t)^(-k). At k=1 the window e^(−u)≪x≪1 contributes e^(−u)∫dx/x, while its two end regions contribute O(e^(−u)); this also follows by partial fractions. At k=1 the two competing decay mechanisms have the same rate, producing the extra time factor.

## Archive draws

- [Live-prime lifetime coupling](https://github.com/eliottcassidy2000/math/commit/9b8cfbd9f51e2018f6a382361855a3c0e2cec924): couple the same hidden marks across cutoffs instead of redrawing the winners.
- [Ternary tetrahedral seam completion](https://github.com/eliottcassidy2000/math/commit/6dd8e89f307d732fbe2b3bd30d61d57c1dce1461): use a common coordinate on overlaps. Here a common rescaling of the two Poisson coordinates is what gives stationarity.
- [A000568 marked research frontier](https://github.com/eliottcassidy2000/math/commit/eecc72af477ea9a51c49d71bfb6fca2ffdab9aa3): track which mark a compressed observable actually preserves. Here observing the height alone retains a Markov transition, but the jump-Palm law is not the stationary law of the height.
