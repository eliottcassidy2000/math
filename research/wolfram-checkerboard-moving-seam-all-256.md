# An exact moving-checkerboard seam across all elementary rules

A single cell at site 0 starts the reference row X. Keep the same step seed on x≤0 and append the even checkerboard (ones on positive even sites) or the odd checkerboard (ones on positive odd sites) to obtain Y. The property tested is X_t(x)=Y_t(x) for every x<t and all t≥0. No equality at the boundary x=t is required. This tests the prescribed seed and two prescribed tails, not a distribution on seeds or the stationary center's time statistics.

| Right seed | Always agrees on x<t | Of these, also agrees on x=t | First failure times 1,2,3,4 |
|:-|--:|--:|:-|
| Even checkerboard | 96 | 63 | 0,120,31,9 |
| Odd checkerboard | 45 | 31 | 128,61,18,4 |
| All ones (control) | 61 | 48 | 128,59,4,4 |

Of the 256 rules, 36 pass both checkerboards, 60 only even, 9 only odd and 151 neither. **Time 4 is sufficient and necessary** as a universal test horizon here: rule 3 first fails at time 4 for both phases. Some passing examples have a tail that ceases to alternate. Restricting to the 64 rules that fix checkerboards in physical coordinates, 13 pass even and only rule 15 passes odd. Among the 64 that interchange both phases every step, 28 pass even and 14 pass odd.

Rule 30 passes even (with a boundary toggle at odd times) and fails odd at time 2. Rule 90 fails even at time 2 and odd at time 1. Thus the Gilbreath Pascal parity rule and Rule 30 share neither this seam nor its passing phase. The underlying issue is not simply parity: retaining a boundary bit and a marked tail phase lets two different local rules give different wedge equalities on prescribed inputs. The [Gilbreath staircase address card](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/gilbreath-staircase-address-survival.md) gives the related warning for integer differences: the address of a dependency boundary is not invariance inside it. The [Rule 30 staircase construction](https://github.com/eliottcassidy2000/math/blob/a6c61ff7f53a972dfd671f71550858bf5edffe12/research/rule30-transparent-staircase-exact-defect-front.md) proves a stronger full defect formula for its particular family.

## Exact finite reduction

In moving coordinates j=x−t the update at j reads j,j+1,j+2. For X, write u,v,e for j=−2,−1,0, and b for the uniform bit at j≥1. This uniform half-line follows by finite speed even when the all-zero background is not quiescent. For Y, write z for j=0. For j≥1 it equals the independently evolving period-two row, since the moving stencil never looks left. Denote its two bits (on even and odd j) by p,q.

Assuming equality on j<0 now, it holds on j≤−3 at the next time regardless of z,p,q. At j=−2 and −1 the exact two tests are
`f(u,v,e)=f(u,v,z)` and `f(v,e,b)=f(v,z,q)`. If either fails, this is the first failure at the next time. Otherwise the next seven-bit state is
`(f(u,v,e), f(v,e,b), f(e,b,b), f(b,b,b), f(p,q,p), f(q,p,q), f(z,q,p))`.
Initialization is (0,0,1,0,p,q,1). Thus testing until repetition proves the result for all times, including whether the edge itself remains equal. No behavior of a finite interior cone is assumed after it has been discarded. For arbitrary right-tail period k the same proof works with a k-bit cyclic tail replacing p,q, and at most 2^(k+5) states. It is a decision procedure for wedge equality for a *given* periodic tail, not an all-period classification or solution to a Rule 30 prize.

## Replay (JavaScript)

```js
function inspect(r,p,q){
  let u=0,v=0,e=1,b=0,z=1,t=0,conflict=false; const seen=new Map(), orbit=[];
  const f=(a,b,c)=>r>>(4*a+2*b+c)&1;
  while(1){
   const s=[u,v,e,b,p,q,z].join("");
   if(seen.has(s))return {ok:true,mu:seen.get(s),period:t-seen.get(s),same:!conflict,orbit};
   seen.set(s,t); orbit.push(s);
   if(f(u,v,e)!==f(u,v,z)||f(v,e,b)!==f(v,z,q))return {ok:false,fail:t+1,orbit};
   conflict ||= z!==e;
   [u,v,e,b,p,q,z]=[f(u,v,e),f(v,e,b),f(e,b,b),f(b,b,b),f(p,q,p),f(q,p,q),f(z,q,p)]; t++;
  }
}
for (const [p,q] of [[1,0],[0,1],[1,1]]) {
  const entries = Array.from({length:256}, (_,r)=>inspect(r,p,q));
  const ok = entries.filter(x=>x.ok);
  console.log([p,q], ok.length, ok.filter(x=>x.same).length,
    [1,2,3,4].map(t=>entries.filter(x=>x.fail===t).length));
  if(entries.some(x=>!x.ok && x.fail>4)) throw Error("late failure");
}
```

Independent spatial-row verification: trim arrays initialized on [−60,60] by one cell per side per time step through t=20. In the remaining interval, j<0 maps to the first 60 array entries. All 921,600 pairwise cell comparisons, aggregated by the first time at which a difference appeared, matched the finite-state test.
