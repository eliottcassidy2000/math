# Weighted near-doubling phase annulus: exact census and no consecutive complete gaps

2026-12-26. Continue the [weighted two-wing ratio cap](https://github.com/eliottcassidy2000/math/commit/fddc6b33e641bd3204764c6349477b4252833623) and [old centered residue census](https://github.com/eliottcassidy2000/each-problem/commit/05a554905160023ce11f28c3d9409daa7a57405d). For a six-faster-comb cover of one complete c-safe gap at radius1/14, its smallest larger ratio s=d/c satisfies s<17024/8739. The weighted phase fence makes the near-doubling regime far more rigid than the previous upper-only residue test.

**Theorem.** If the six speeds are fixed and 19/10≤s<17024/8739, no two consecutive complete c-safe gaps can both be covered. Thus if these six cover any interval containing two consecutive full c-safe gaps, necessarily d/c<19/10. This applies to actual integer speeds and fixed gap indices, not independent phases for different gaps.

## Exact annulus

Write s=p/q reduced, h=p−2q<0 and z_k a centered representative of h(2k+1) mod2q. Put A=563q−270p, B=131p−140q. The weighted phase fence is exactly the necessary pair

    315 |z_k| < A,     980 |z_k| ≥ B.            (1)

Indeed u=|z_k|/(2q), and lower u≥(131p−140q)/(1960q). The new B is positive in this whole range. Let lo be the smallest integer ≥ceil(B/980) of parity h, and hi the largest integer ≤floor((A−1)/315) of that parity. Then over one q-period of k the admissible count is exactly 0 if hi<lo, otherwise hi−lo+2, because all permitted parity residues appear once and the positive and negative annuli are disjoint. This counts eligibility only.

## No consecutive eligible pair

For s in this range,
    |z|/q < U(s)=(563−270s)/315 ≤ U(1.9)=10/63,
    |z|/q ≥ L(s)=(131s−140)/980 ≥ L(1.9)=1089/9800.

Consecutive centered representatives in the annulus cannot wrap modulo2q: a wrapped increment has magnitude ≥2q−2|h|≥1.8q, whereas both have magnitude less than (10/63)q. Consequently their signed difference would be exactly 2h, of magnitude

    (908/8739)q < 2|h| ≤ q/5.

If they have the same sign, separation is at most (U(s)−L(s))q. U decreases and L increases; the maximum width at s=1.9 is 10/63−1089/9800 < 908/8739. Impossible. If opposite signs, separation is at least 2L(s)q≥(1089/4900)q>q/5, impossible again. Thus every adjacent gap pair contains an ineligible gap by the same named residue test. No counting of overlap twice occurs.

The upper bound s<17024/8739 alone already excludes larger ratios, so any actual complete coverage of two consecutive gaps forces s<1.9, even without assuming it is near doubling. This does not apply to arbitrary isolated windows that contain fewer than two full gaps.

## Exact arithmetic replay

All 3,660 reduced pairs in this ratio range with q≤500 were checked: exact annular census and no adjacent passing residues even at cyclic wrap. The largest observed eligible fraction was 2/33 (small-denominator rounding; not claimed as global density maximum). The analytic no-consecutive proof is independent of the cutoff.

```js
function gcd(a,b){while(b)[a,b]=[b,a%b];return Math.abs(a)}
let checks=0,best=0;
for(let q=1;q<=500;q++)for(let p=Math.ceil(19*q/10);8739*p<17024*q;p++){
 if(gcd(p,q)!==1)continue;
 let h=p-2*q,A=563*q-270*p,B=131*p-140*q,word=[];
 let lo=Math.ceil(B/980),hi=Math.floor((A-1)/315),par=Math.abs(h)%2;
 if(lo%2!==par)lo++;if(hi%2!==par)hi--;
 let expected=hi<lo?0:hi-lo+2;
 for(let k=0;k<q;k++){
  let z=((h*(2*k+1)+q)%(2*q)+2*q)%(2*q)-q;
  word.push(315*Math.abs(z)<A&&980*Math.abs(z)>=B)
 }
 let n=word.filter(Boolean).length;
 if(n!==expected||word.some((v,i)=>v&&word[(i+1)%q]))throw Error("phase");
 best=Math.max(best,n/q);checks++
}
console.log({checks,best})
```

Archive lenses: [exact phase-period beat](https://github.com/eliottcassidy2000/each-problem/commit/05a554905160023ce11f28c3d9409daa7a57405d) retains detuning; [physical wedge weights](https://github.com/eliottcassidy2000/math/commit/fddc6b33e641bd3204764c6349477b4252833623) force an annulus rather than a central ball; [literal address holonomy](https://github.com/eliottcassidy2000/math/commit/b3afcc2b4616dcb5662933f719bfca2cb7e87c72) keeps the named successive steps. This is an exact restricted gap-sequence obstruction, not a complete lonely-runner argument.
## Sharp density of the necessary annulus over all reduced ratios

The maximum eligible fraction 2/33 is in fact globally sharp in the stated ratio range, uniquely attained at p/q=64/33. Indeed the count is at most (U(1.9)−L(1.9))q+2 by the parity spacing, so for q≥154 the fraction is ≤10/63−1089/9800+2/154<2/33 by exact rational comparison. For q≤153, only 348 reduced pairs fall in the ratio range; the replay above restricted to q≤153 verifies count·33≤2q and equality only at (p,q)=(64,33), where lo=hi=4. The fraction 2/33 is sharp only for this necessary phase filter, not the count of realized covers.
