# The #50 renewal floor retains partial prime density below the PNT threshold

Euler's logarithmic-band pressure uses the uniform short-interval prime number theorem, giving a floor h/log(1/h)^C for every C>5.9571741 at alpha=1. A short interval need not have a full prime asymptotic to carry positive renewal mass. Keeping the documented lower fractions below the PNT threshold improves the same construction:
```
min(mu((x-h,x)), mu((x,x+h))) >>_K,C h/(log(1/h))^C
for every C>5.8868718705...
```
uniformly in compact interior intervals K. Using the finer lower-fraction table in Runbo Li's v8 preprint in place of the published lower bound gives C>5.7572598895... by the identical argument. These constants are thresholds for this sufficient pressure construction, not a sharp asymptotic for the law or a proof of the finite-derivative conjecture.

## The arithmetic pressure, with both scales present

Let f(theta) be an increasing lower step function for the fraction of the expected prime count guaranteed uniformly in intervals of length P^(theta+epsilon), for every fixed epsilon>0. Use
```
f(theta) = 1    on (17/30,1),
           .09  on (.525,17/30),
           0    elsewhere below.
```
The first comes from [Guth–Maynard, uniform prime asymptotic](https://annals.math.princeton.edu/2026/203-2/p06); the second is the explicit final [Baker–Harman–Pintz lower count, p. 561](https://www.cs.umd.edu/~gasarch/BLOGPAPERS/BakerHarmanPintz.pdf#page=31). Shorter intervals give the same lower fraction in longer ones by partition, including any endpoint factor that can be absorbed into the epsilon margin. For the v8 preprint, retain the top interval and use lower fractions .004,.075,.134,.169,.209 on consecutive .001-wide bands starting at .520, and .249 from .525 to 17/30, by [Li, Theorem 2](https://arxiv.org/html/2308.04458v8#S1).

For jumps a(P)=(log(P/(P-1)))^alpha, 0<alpha<=1, tilt normalized head mass by t^nu, t=log(1/delta) for deficit delta. The renewal pressure is
```
I_alpha(nu) = (1/alpha) integral_0^1
                  f(theta) [1+(1-theta)/alpha]^nu dtheta.
```
At alpha=1 this is the sum of an integral on [1,43/30] and .09 times a second on [43/30,59/40]. On any strict pressure surplus I_alpha(nu)>1 the floor exponent nu+2 is valid. Evaluating the elementary integrals gives the stated roots; the Li table simply adds weighted intervals instead of raising the density across the entire lower strip.

## Derivation and stopped mass

At an early node take P with a(P)=delta and write p=P+u for a candidate next prime. On compact ranges in 0<log u/log P<1,
```
delta' = delta-a(p) = (1+o(1)) alpha delta u/P,
t'/t = 1+(1-log(u)/log(P))/alpha+o(1),
(w'/delta')/(w/delta) = (1+o(1))/(alpha u).
```
For each compact subband away from step endpoints, uniformly partition the offset interval into bins [u,(1+eta)u], with eta a small fixed constant. The number of primes is at least (f-o(1)) eta u/log P in these bins, by the appropriate uniform estimate (the length exponent is interior to its permitted range). Weight each bin by the minimum inverse offset and the minimum power of the ratio. Summing over bins and then sending eta down to zero proves a liminf lower bound I_alpha(nu) for the tilted child/parent mass ratio, after compact inner approximation. On a strict surplus, fix one such compact union with ratio at least one for all sufficiently small deficits. This proof retains the 9% lower mass below the PNT threshold rather than treating that band as missing.

Use the same finite initial prime head until its deficit is uniformly small. Use the compact ratio packet only until t reaches the last-step threshold H/(1+(1-.525)/alpha)+O(1), H=log(1/h). Its ratios stay uniformly above one and strictly below the threshold multiplier, so every stopping t is comparable to H and below H by a fixed proportion (except an initial head already past the stop, which is easier). Before then no branch overshoots into an unresolved tiny deficit. Child primes increase, and matched labels are disjoint after imposing absence of every other prime through a single cutoff Y comparable to h^-1/alpha.

The sum of the tilted masses (w/delta)t^nu on stopped nodes is at least the initial value. Undoing the tilt costs H^nu. At each stop the ordinary final landing interval gives mass at least h(w/delta)/H before the common Mertens factor; this is the same short-interval count mechanism as in the previous greedy floor. Mertens adds one further H loss and the residual tail lands with probability bounded below. Thus the final bound is h/H^(nu+2) on either side, using centers x±h/2 as before. If a starting head is already in the final range, the ordinary last gap or direct stop gives a larger contribution. This closes the numerical improvement without requiring any assumptions about exceptional cancellations or proving that the two terminal logarithms are optimal.

Archive prompts: grounded-factory Mellin spectra (dc105046), the centered Mellin cusp (996a4591), and planted Hamilton merge renewal (efb46362). The useful transfers were to weight by the correct power before stopping, keep the partial strip rather than discard it, and count remaining weight at the stopping frontier.
