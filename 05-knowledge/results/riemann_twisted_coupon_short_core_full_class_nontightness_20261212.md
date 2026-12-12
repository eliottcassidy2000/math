# Missed short cores make the full-orbit coupon count non-tight

2026-12-12. The [constant-orbit fan](riemann_twisted_coupon_rare_constant_fan_moment_blowup_20261212.md) breaks raw moments but has vanishing probability of leaving a miss. Genuine periodic cores are different: even if the coupon count excludes every short class, their nearby full classes can force that count to diverge **in probability** along sufficiently divisible odd lengths.

Let T be the signed cyclic shift on m bits (rotate and complement the wrapped bit), v=P(S_m>=A)~κ/m² with A=m−2r, and use the usual center B=(log N_m+x)/(2mv), with x bounded and N_m the number of full orbits. A bank is either round(B) iid uniform words or Poisson of mean B. Let Y_m count missed **full size 2m** classes. For every fixed odd L, along odd multiples m of L,

    liminf P(Y_m >= (m−1)/4) >= 1 − ∏_(d|L) (1−2^(−d))^n_d,
    n_d = (1/(2d)) ∑_(e|d) μ(d/e) 2^e.

In particular, along odd lengths this lower probability is at least 1/2 (L=1). Along any odd length sequence eventually divisible by every fixed odd integer, P(Y_m >= (m−1)/4) tends to one. For example, one can take the least common multiple of the first n odd positive integers. The result does not assert the true all-class cover-time law; in particular a relative divisor correction to the probability of **zero** misses does not imply tightness of the unconditioned full-class count. Conditioning on the actual short-core hits is stronger than deleting those core classes from the count.

## Short charts and a finite independent void limit

Fix L. A signed core of half-period d|L is the lift to length m of a d-bit word by successive complemented copies, so T^d c is the complement of c. The set fixed by T^(2d) has exactly 2^d words: in the infinite extension x_(i+m)=1−x_i, the T^(2d) fixed equation is period 2d, and since m/d is odd this is equivalent to antiperiod d. Möbius inversion for the least half-period gives n_d classes. Distinct lifted center words with half-period dividing L have distance at least m/L: their disagreement mask is L-periodic, so any disagreement repeats m/L times.

At the crossover A²/m~4 log m by the binomial moderate-tail estimate. Two distinct core centers differing in h>=m/L positions have overlap o(v), uniformly over this fixed finite set. Indeed, on a joint hit the sum U of the random signs on their m−h shared positions must be at least A (the two score reads are U±V). Its probability is at most exp(−A²/(2(m−h))) by the fair-sign Chernoff bound, which is o(m^−2); if h=m the overlap is empty. Thus the neighborhood union over any subset J of these classes has mass

    v ∑_(c∈J) 2d(c) + o(v).

The ordinary center has Bv -> (log 2)/2. For odd m the full classes are asymptotic to 2^m/(2m), since all proper half-periods divide m and are at most m/3; the total count of their words is O(m 2^(m/3)). In either bank model the void probability for the above union tends to ∏_(c∈J) 2^(−d(c)); inclusion–exclusion gives independent limiting core-miss indicators. For a fixed d the same statement applies at radii r−2 and r+2, coupled to the same bank: the probability that a core is hit at the outer radius but not the inner one is bounded by the expected number of bank samples in the difference of the two neighborhoods. By a union over its 2d centers this is at most B·2d times the difference of the two ball masses, and this is o(1) since each adjacent shell near r is O((A/m)v). This argument does not require independence between a core and its descendants.

## Why a short miss is a large full-class miss

For each two-bit modification w of c, couple the signed rotations by matching their shifts. The orbit neighborhood of w at radius r lies between the core neighborhoods at radii r−2 and r+2. Thus, outside a probability-o(1) exceptional event for the finite bank of cores, each core and **every** two-bit descendant have the same hit status.

These descendants really have full period for m/d>4. If w were fixed by T^(2e) with proper e|m, first consider the case d not dividing e. The shift then moves c by at least m/d (the nonzero disagreement repeats with period d) but it can move c by at most four because it fixes w. In the remaining case d|e, the shift fixes c and w, so the unsigned two-site difference mask is invariant under the shift by 2e. Every cycle has odd length m/e>=3, which cannot divide its weight two. This excludes every proper period. Dividing the binomial(m,2) descendants by the maximal orbit size 2m gives at least (m−1)/4 distinct full classes per short core. No disjointness between different fans is needed for the lower bound.

Now for odd d tending to infinity, n_d = (2^d+O(d 2^(d/3)))/(2d). The sum of n_d 2^(−d) over odd d diverges. With L the least common multiple of an arbitrarily large but fixed initial stack of odd d, the product in the theorem can therefore be made arbitrarily small. For any odd length sequence eventually divisible by each such L, take the limit along that sequence with L fixed first. This yields the in-probability claim without any growing-dimensional independence estimate.

## Replay and archive connections

An exhaustive replay checks 1,512 marked two-flip descendants of short cores through length 17. The overlap decomposition is related to [the two-cap central-window calculation](https://github.com/eliottcassidy2000/math/commit/b9c6f0a41e448836e72378b98d285052e36301b8); here only fixed positive fractional separation is needed.

- [Cyclotomic squarefree layers and primitive necklaces](https://github.com/eliottcassidy2000/math/commit/73f66e160bc93af05bd1ea77d22e7061e2602a50): primitive objects, not all words of the dividing period, are the independent limiting anchors.
- [The Burnside phi-core kernel](https://github.com/eliottcassidy2000/math/commit/fe2d5a1e10e1477c42a925c27dc4434698038f2b): restricting to fixed odd divisor data first makes a product accessible; taking a limit over the divisor bank then reveals what a single chart misses.
- [Marked subgroup seams](https://github.com/eliottcassidy2000/math/commit/a19c2d3a9b591c5f8c799284fe84209e953a8c8c): the short stabilizer constrains the shape of nearby descendants, even when those descendants themselves have trivial stabilizer. This is an analogy, not an identification with the seam groups.

```js
function checkTwoFlipFans() {
  let count=0;
  for(let m=5;m<=17;m+=2) {
    const N=1<<m;
    const T=x=>((x<<1)&(N-1))|((x>>(m-1))^1);
    const period=x=>{let s=1,y=T(x);while(y!==x){y=T(y);++s;}return s;};
    for(let x=0;x<N;++x) {
      const d=period(x)/2;
      if(m/d<5)continue;
      for(let i=0;i<m;++i) for(let j=0;j<i;++j) {
        if(period(x^(1<<i)^(1<<j))!==2*m)throw Error([m,d,x,i,j].join());
        ++count;
      }
    }
  }
  return count;
}
console.log(checkTwoFlipFans()); // 1512
```
