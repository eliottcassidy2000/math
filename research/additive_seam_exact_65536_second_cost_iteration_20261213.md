# Exact unrestricted 65,536-row additive seam: 268,402,688

The [32,768-row second-cost argument](https://github.com/eliottcassidy2000/math/blob/8fa33a677db084635083607f2f521f8381d068de/research/additive_seam_exact_32768_second_cost_iteration_20261213.md) repeats. At 32,768, use its half floor 16,770,402 in the branch with no optimal half. For total at most 67,095,120 the signed caps restrict directions to counts at most 1,550 or between 11,432 and 13,512. Both high subspace sizes 2,048 and 4,096 fail the coupled rectangle test at the upper endpoint, which maximizes the margin by the same slope check. The branch with an optimal half has next cost at least 67,092,480+12,288. Thus every nonminimum at 32,768 costs at least 67,095,122.

The signed recurrence with this new half floor states that at 65,536 every board lacking an optimal half costs at least 268,403,239, rounded to 268,403,240 by parity. This exceeds the quotient construction's 268,402,688. The matched join proves that minimum and forces all optimal masks to be eight parallel affine thirteen-flats. The nonoptimal floor is not claimed attainable.

Append this replay to the signed-cap definitions and floor function of the linked proof (before its fixed parameters).
```js
const q=32768,H=16770402,B=67095120,s=1550,l=11432,h=B-4*H;
const f=model(15).f;
for(let m=s+1;m<l;m++) if(f(m)<=B)throw Error("middle band");
if(2*l-h<=s||4*H/(q-1)<=s)throw Error("band consistency");
const sizes=[];
for(let u=2;u<=q;u*=2){
 const b=u-1;if(s*(q-u)+h*b>=4*H+l&&l*b<=B)sizes.push(u);
}
if(sizes.join()!=="2048,4096")throw Error(sizes);
for(let u of sizes){
 const b=u-1,N=q*(q/u-1),x=B-b*h,k=Math.floor(2*x/N);
 const p4=m=>2*m*(q-2*m)*(q-u)/q;
 const S=k*(2*x-N*(k+1)/2);
 if(2*Math.floor(2*(B-b*l)/N)>=b||p4(h)-p4(l)>=-4*b*(h-l)||4*b*x-4*S-b*p4(h)>=0)throw Error("rectangle");
}
if(floor(16,67095122)!==268403239)throw Error('floor');

```
