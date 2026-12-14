# One third of driver sites: a two-draw bound for the random fold clock

Extend the [quarter-hole two-draw proof](https://github.com/eliottcassidy2000/abstract-structures/commit/12cef03eb9e8bb615e7455d5d892aed8d57196e2) by counting first **drivers** rather than lower-half outputs. With fresh iid masses bounded above by β/(C+1), and bounded below by α/(C+1) off h≤(1/3−η)C exceptional sites, the same single-rail and two-rail limiting laws hold on scale twice the actual driver mean 2µ_C, for in-cap entrances with growing widths. Constants α,β,η are positive and fixed. No contiguous supported band or smoothness assumption is required.

**Two-step center minorization.** Write S for the nonexceptional sites. Fix any virtual center x∈[0,C] and any target y≥0. Over all C+1 possible first drivers e, put z=|x−e| and use the unique designated second driver z+y. Exclude at most h first drivers outside S, at most 2h first drivers whose designated second driver is an exceptional site, and at most 2y whose second driver is above C. The last two counts use that z has at most two preimages. Thus there are at least
```
C+1−3h−2y
```
distinct ordered pairs in S×S that hit y after two unrestricted folds. For 0≤y≤floor(η C/2), this is Ω_η(C), simultaneously for all x. Each pair has probability at least α²/(C+1)². This gives a common lower-band minorizing measure for P², so the center mixes geometrically with constants independent of C. It also gives a lower bound on the probability of visiting a whole short window around zero in two draws, not just pointwise overlap of one-step rows.

**Large radius.** For a step-two interval centered at x with radius k, align the virtual center with x at the start of a two-draw trial. If the first fold leaves radius k', its actual midpoint differs from the virtual output z by exactly k−k': when the driver is exterior both coincide, and otherwise the top height is k+z, so midpoint plus radius equals k+z. If k'≤3k/4 we are done. Otherwise the discrepancy is <k/4. Require the designated two-step output y to be in [0,R], R=floor(min(η,1/4) k). Then |second driver−z|≤k/4, so it is within k/2 of the actual midpoint. This strict interior fold makes the new radius at most 3k/4 (the new top is at most k'+k/2 and the bottom is nonnegative). All these pair events are disjoint across target y and have total probability Ω(k/C) for growing k. Iterating the two-draw trials over dyadic radius bands bounds the expected time above threshold K by O(C/K). Crossing below K leaves radius of order K by the two-preimage bound.

**Transfer of the limiting clock.** The [shifted stationary-weight calculation](https://github.com/eliottcassidy2000/abstract-structures/commit/40012b4ebcc1f0bda60eac7c97bc98386a426414) only needs bounded site masses and geometric mixing. Its stationary weight varies by O(C^−2) over a fixed number of sites away from the boundary. The mean is Ω(C), because a positive fraction of sites above C/2 belong to S. The stationary hazard for each fixed centered offset is therefore 1/(2µ_C)+O(C^−2), uniformly, and each one-step hazard is O(1/C). For blocks of floor(sqrt C) steps, total mixing error in summing hazards is O(1/C) by the P² bound; two virtual hits cost O(b²/C²) in a block of length b. This gives the uniform continuous transition rates at fixed k on scale 2µ_C, exactly as for uniform drivers. The large-radius bound reduces growing entrances to this finite-radius clock; sending K to infinity yields the usual single-rail W. The [two-rail stopping identity](https://github.com/eliottcassidy2000/math/commit/2cf06af6077c8e2caacc427b23086f7aeb7af62e) uses only these uniform-in-center fixed-width limits and gives W plus an independent rate-2 exponential. Neither law is claimed for the prime-gap tape.

**Limit of this particular two-step estimate.** Take C=3m, x=2m, S={m,m+1,...,3m}, and uniform masses there. Exactly a third of the sites are removed up to the endpoint normalization. The first output is at most m. For y bounded, a designated or arbitrary second driver hitting y must use a first output at least m−y, which allows at most 2(y+1) ordered pairs total. In particular the two-step mass at zero is only O(C^−2), not a uniform Ω(1/C). This does not rule out longer-step minorization or universality at the one-third boundary.

Replay checks the combinatorial majorization for 2,391,226 small support/center/target cases, and rechecks the limiting example exactly.

```js
let checks=0;
for(let C=2;C<=12;C++)for(let bank=1;bank<(1<<(C+1));bank++){
 const S=Array.from({length:C+1},(_,i)=>i).filter(i=>(bank>>i)&1),h=C+1-S.length;
 for(let x=0;x<=C;x++){
  const hist=Array(C+1).fill(0);
  for(const a of S)for(const b of S)hist[Math.abs(Math.abs(x-a)-b)]++;
  for(let y=0;y<=C;y++){if(hist[y]<C+1-3*h-2*y)throw Error([C,bank,x,y]);checks++;}
 }
}
for(let m=1;m<=40;m++)for(let y=0;y<=m;y++){
 const S=Array.from({length:2*m+1},(_,i)=>m+i);let n=0;
 for(const a of S)for(const b of S)n+=+(Math.abs(Math.abs(2*m-a)-b)===y);
 if(n>2*(y+1))throw Error([m,y]);
}
console.log(checks);
```
