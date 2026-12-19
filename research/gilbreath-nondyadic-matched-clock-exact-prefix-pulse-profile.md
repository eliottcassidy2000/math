# Exact earliest-deadline profile for the non-dyadic matched feeder

Extend [the exact period and half-density result](https://github.com/eliottcassidy2000/math/blob/bb311a51b83668a7672c8658bb075c8b976e7bef/research/heraclitus-gilbreath-nondyadic-matched-clock-binary-feeder-period.md). Let s=2^r, r≥1, q=s+1, with boundary ones at multiples of q. In width q, the first s slots are binary and the last starts at H. All clocks below are moving times after launch. This concerns that marked last slot, not the full strip, whose sharp worst date is q(H−1).

Let L=2sq. Every binary feeder into the last slot has exactly sq ones in every period L. The minimum prefix count among all entrance phases at T=sa+b, 0≤b<s and 0≤T≤L, is exactly
```
F(T) = floor(a²/4) − max(0,a−q)
     + max(0,min(b,a)−floor(a/2)) + min(b,max(0,a−q)).
```
After each full period add sq and repeat. The last possible time of pulse h=H−1 is the first T with F(T)≥h. This is true even though the minimizing phase may depend on T: with finitely many phases, the maximum h-th arrival is the first horizon by which every phase has at least h pulses. At q=17 and H=17 the exact cutoff is 119, versus 272 for the unrestricted strip. At q=3 this gives pulse times 3,6,8,9,11,12, as in the original check.

## Proof

In F₂ the feeder x obeys x(t) XOR x(t−s)=bdy(t). Separate residue lanes as t=l+s j for l=1,…,s. The first and second toggles in one period are at j=l and j=l+q, because q≡1 mod s. Each lane has one freely selectable initial bit; the trajectory is one on the interval l≤j<l+q, or on its complement. A prefix observing m points in lane l therefore has an exact minimum contribution g_l(m)=min(C,m−C), C=clamp(m−l,0,q). The lane choices are independent because the first s binary output bits invert the triangular input map. For T=sa+b, lanes 1,…,b see a+1 points and the others a.

At whole lane rounds a≤q, sum g_l(a) to get sum_{l=1}^{a−1} min(l,a−l)=floor(a²/4). For q<a≤2q add the fictitious lane l=q. For l≤a−q its g_l(a) is constant a−q, and for a−q<l≤q it is min(l,a−l). Replacing min(l,a−l) by a−q on the initial range adds exactly as much as removing the tail q<l<a from the triangular sum. Thus including the fictitious lane still gives floor(a²/4). Removing its value a−q proves the correction. In a partial round a<2q, the increment g_l(a+1)−g_l(a) is 1 just when l≤a<2l or when l+q≤a. These cases are disjoint because l<q. Counting those l≤b gives the last two terms in the formula.

The quadratic profile is relevant well before the long-time half density: uniformly for 0≤x≤2, F(floor(s²x))/s²→x²/4. Consequently if h/s²→η with 0<η<1, the sharp deadline divided by s² tends to 2√η. On this scale estimating by 2h from density alone would predict 2η, which is strictly smaller. Neither comparison gives a prime-gap construction.

Check: compared the closed formula with the direct independent-lane minimum at all 44,203 prefixes in the first periods for q=3,5,9,17,33,65,129. Both at period endpoint and in the partial-round cases they agree exactly.
