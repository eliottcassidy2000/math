# A zero guard prices clustered failures by a matching

Use the [one zero guard](https://github.com/eliottcassidy2000/math/blob/e4af43ec93359426b4192e5a764cae2b0c93b44e/research/gilbreath-one-guard-linear-mass-certificate.md). For a positive odd wall x with x₀=1, set
```
g₀=0, g_{t+1}=|x_t−g_t|,   h_t=(g_t−(t mod 2))/2,   E=Σ_{t=1}^N h_t.
```
The h are nonnegative integers and h₀=h₁=0. Here E is half the excess over the guard's alternating baseline.

## Sharp mass bound for a prescribed height envelope

Suppose x_t ≥ 1+2d_t at depths t=1,…,N−1, for given nonnegative integers d_t. The **least possible E** is the maximum total d-weight of a set of nonconsecutive depths. In particular, E admits a certificate by a maximum-weight matching on a path, and E can pay for at most 2E nonunit depths. Both are sharp in the class of folded nonnegative integer rows having the prime wall parity profile. They are not frequency bounds for consecutive primes unless E itself is bounded there.

Indeed x_t ≤ g_t+g_{t+1}=1+2(h_t+h_{t+1}). On the nonconsecutive marked depths these adjacent h pairs are disjoint, proving the matching lower bound. To attain it, start with h₀=h₁=0 and use h_{t+1}=max(0,d_t−h_t). If S_t is the partial sum through t, then S_{t+1}=max(S_t,S_{t−1}+d_t), exactly the include-or-skip recurrence for the matching value. Choose x_t=g_t+g_{t+1} (also at t=0). This produces precisely the chosen guard trace and meets every lower requirement. Two consecutive nonunit depths can be paid for by one unit of guard excess, using an isolated height-one spike in h away from t=0,1; disjoint copies attain the 2E count. The matching certificate need not be the exact E for a specified wall, since a fixed x need not choose the sum branch.

To check physical fold realizability, start from the singleton last row with the desired last wall value. Given a constructed child row y, start its parent at the desired positive odd wall value and set each new entry equal to its predecessor plus the corresponding y entry. The parent folds to y exactly. Its first member is odd; its second member is even, because the first child is odd; the rest stay even, since the remaining children are even. Thus this is attained by a genuine absolute-difference cone, not merely a formal recurrence. The input row is strictly increasing and is not claimed to arise from prime gaps.

## One isolated departure: height, lane, and location

If x is identically 1 except for x_r=2d+1, d≥1, r≥1, the guard jumps to 2d+1−e at time r+1, where e=r mod 2. Then it drops by one per fold until it resumes the alternating baseline. After the guard has returned:
```
E = d(d+1) for even r;    E = d² for odd r.
```
For an even r the excess digits h are d,d,d−1,d−1,…,1,1. For an odd r they are d,d−1,d−1,…,1,1. Since d² < d(d+1) < (d+1)², one mass pool gives both the exact failed height and the lane even when the location is unknown. One additional linear pool with depth weights, W=Σ t h_t, gives its exact location: W=rE+C(d,e), where C(d,e) is the first moment of the displayed list indexed from 1. This assumes exactly one isolated departure and a horizon with the complete guard tail. A different trace can have the same E when there are multiple departures.

This is a discrete square-versus-double-triangular split: the two lanes differ by precisely one unmatched copy of d. Compare the square/triangular boundary growth in the [two-axis figurate atlas](https://github.com/eliottcassidy2000/math/blob/49f8d28d1b500bbc4fe5dd2dac21e3884706ce79/04-computation/figurate_two_axes_macmini_S109.py). The separate [two-guard inverse](https://github.com/eliottcassidy2000/abstract-structures/blob/5c5d515ac737a2dc03c6cac3eabfd3f8701ded1c/abstract-concepts/gilbreath-pooled-loss-two-guards.md) can reconstruct arbitrary integer wall trajectories when all marked depths are available; the two pooled scalars here do not supplant that.

## Replay

The following checks 1,092 height profiles, 7,107 individual guard steps with explicitly realized folding rows, and 2,500 isolated departures.
```js
const fold=a=>a.slice(1).map((x,i)=>Math.abs(x-a[i]));
let profiles=0,steps=0,spikes=0;
for(let m=1;m<=6;m++)for(let z=0;z<3**m;z++){
  let q=z,d=[];
  for(let j=0;j<m;j++){d.push(q%3);q=Math.floor(q/3);}
  let h=[0,0];
  for(let t=1;t<=m;t++) h.push(Math.max(0,d[t-1]-h[t]));
  const x=h.slice(1).map((v,i)=>1+2*(v+h[i]));
  let a=[x.at(-1)];
  for(let t=x.length-2;t>=0;t--){
    let y=[x[t]]; for(const b of a)y.push(y.at(-1)+b); a=y;
  }
  let g=0;
  for(let t=0;t<x.length;t++){
    if(a[0]!==x[t])throw Error('row');
    a=fold(a); g=Math.abs(x[t]-g);
    if(g!==2*h[t+1]+((t+1)%2))throw Error('guard');
    steps++;
  }
  let best=0;
  for(let s=0;s<(1<<m);s++)if(!(s&(s<<1)))
    best=Math.max(best,d.reduce((v,w,j)=>v+w*((s>>j)&1),0));
  if(best!==h.reduce((v,w)=>v+w,0))throw Error('matching');
  profiles++;
}
for(let r=1;r<=50;r++)for(let d=1;d<=50;d++){
  let g=0,S=0,W=0;
  for(let t=0;t<r+2*d+3;t++){
    g=Math.abs(1+2*d*Number(r===t)-g);
    let h=(g-((t+1)%2))/2; S+=h; W+=(t+1)*h;
  }
  let e=r%2,C=0;
  for(let j=1;j<=2*d-e;j++) C+=j*Math.floor((2*d+2-e-j)/2);
  if(S!==d*(d+1-e)||W!==r*S+C)throw Error('spike');
  spikes++;
}
console.log({profiles,steps,spikes});
```
