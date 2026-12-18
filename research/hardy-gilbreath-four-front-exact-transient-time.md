# Exact settling time for the fourth moving front

Take the lower-third two-cycle of the [four-front reflected return](https://github.com/eliottcassidy2000/math/blob/563e1784a69a1122e14f4b3a5db494ed273f3181/research/gilbreath-four-moving-fronts-no-second-period-doubling.md). The second height is b, the third samples u<v, write z=b−v and δ=z−u, with 0≤u≤z and u+z<b. Start the fourth height at an integer x in [0,b], in the source's named phase. Count iterations of the sampled two-step return, not individual adjacent differences or the earlier transient before the lower fronts settle.

If z=0 the return is already fixed. Otherwise put
```
h = max(0, ceil((x−z)/(2z)))
r = |x−2hz|
L(r) = max(0, ceil((u−r)/(2δ)))  if δ>0, and 0 otherwise
```
Then the **first fixed sampled time** is exactly **h+L(r)**. Uniformly over the allowable parameters and all such x at a fixed b≥1, the sharp worst time is **floor(b/2)**.

## Exact time, not just fixed height

Above z the return is |2z−x|. It either subtracts 2z without leaving the upper zone or takes one reflection step into [0,z]. The first time in [0,z] is h, and the value there is r. The intervals for a positive upper time h are ((2h−1)z,(2h+1)z], in which the final reflection distance is |x−2hz|. Nothing in the upper phase is fixed.

Once below u, for δ>0 the distance to u changes by subtracting 2δ when it is large enough; the last step either crosses into [u,z] by an increment, or reflects below the cutoff into that same fixed interval. More explicitly, for distance d=u−r>0, a continued step strictly below u occurs exactly when d>2δ and leaves distance d−2δ. Therefore the first fixed time after the upper phase is L(r). When δ=0 every point of [0,z] is fixed already.

For a fixed pair (u,z) with z>0, also set H=ceil((b−z)/(2z)). The exact worst time over x∈[0,b] is
```
max( H + L(max(0,2Hz−b)), H−1 + L(0) ).
```
The last upper-time interval may be truncated, so its closest point to 2Hz gives the first expression. All earlier intervals are complete and attain r=0; the largest uses h=H−1. This distinction matters when deciding whether the two slowest stages can occur consecutively on the same trajectory.

## Sharp bound using only b

For z=1 the bound follows directly from H=ceil((b−1)/2) and L=0. For z≥2 with b−z≥3, the upper bound H is at least one below ceil((b−z)/2), since 2z≥4. The lower phase takes at most ceil((z−1)/2) (if δ>0 then u≤z−1). Hence the sum is at most floor(b/2). If z≥2 and b−z≤2 then H=1 and u≤1, so the total is at most 2; for b=3 the only such case has u=0 and the bound is 1. For b≥2, take u=0,z=1,x=b, so v=b−1 and the lower-third pattern is valid; it attains the claimed bound. For b=1 the return is the identity.

This quantifies a synthetic zero corridor after the lower front phase is entered. It is neither a uniform transient estimate for arbitrary-height front trains nor a prime-window theorem.

## Replay

Checks 893,730 starting states, grouped into 19,375 parameter triples with b≤60.

```js
let checks=0,maxChecks=0;
for(let b=1;b<=60;b++){
 let global=0;
 for(let z=0;z<=b;z++)for(let u=0;u<=z&&u+z<b;u++){
  const del=z-u,v=b-z;
  const f=(x,y)=>Math.abs(Math.abs(x-y)-Math.abs(y-b)), F=x=>f(f(x,u),v);
  const L=r=>del?Math.max(0,Math.ceil((u-r)/(2*del))):0;
  const H=z?Math.ceil((b-z)/(2*z)):0;
  let peak=0;
  for(let x=0;x<=b;x++){
   const h=z?Math.max(0,Math.ceil((x-z)/(2*z))):0;
   const r=z?Math.abs(x-2*h*z):x;
   let a=x,t=0;while(F(a)!==a){a=F(a);if(++t>b+1)throw Error("cycle");}
   if(t!==h+L(r))throw Error(JSON.stringify({b,z,u,x,t,h,r}));
   peak=Math.max(peak,t);checks++;
  }
  const cap=z?Math.max(H+L(Math.max(0,2*H*z-b)),H-1+L(0)):0;
  if(peak!==cap)throw Error("uniform time");maxChecks++;global=Math.max(global,peak);
 }
 if(global!==Math.floor(b/2))throw Error("global worst");
}
console.log({checks,maxChecks});
```
