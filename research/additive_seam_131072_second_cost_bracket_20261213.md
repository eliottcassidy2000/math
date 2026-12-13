# The unrestricted 131,072-row seam: 1,073,675,336–1,073,676,288

**Superseded.** The [all-ranks theorem](https://github.com/eliottcassidy2000/math/blob/6966bb0372208cef3291c9da204542fc7a703689/research/hardy_additive_seam_all_ranks_after_gap_seed_20261213.md) gives the exact upper endpoint 1,073,676,288 and rigid equality. This note records a separate finite lower-bound route.

Extend the [65,536-row second-cost argument](https://github.com/eliottcassidy2000/math/blob/d9e6114b294e4adb4d9fd67335b4bb440ab5d78a/research/additive_seam_exact_65536_second_cost_iteration_20261213.md). At 65,536, in the branch with no optimal half, the nonoptimal half lower bound 67,095,122 and cutoff 268,407,500 give directions of count at most 3,101 or in [22,750, 27,012]. The high directions together with zero again form one subspace. The replay excludes its two possible sizes, 4,096 and 8,192, by the coupled rectangular endpoint test. The first nonminimal board with an optimal half instead costs at least 268,402,688+24,576. Thus every nonminimum at 65,536 costs at least 268,407,502.

Feeding this back into the signed recurrence yields 1,073,675,335 for the no-optimal-half branch at 131,072, rounded up to even. The optimal-half branch is bounded below by the three-bit construction's 1,073,676,288. So the remaining gap is 952; neither attainment of the lower endpoint nor rigidity at this order is claimed.

Append to the inherited signed recurrence:
```js
const q=65536,H=67095122,B=268407500,s=3101,l=22750,h=B-4*H;
const f=model(16).f;
for(let m=s+1;m<l;m++) if(f(m)<=B)throw Error("middle band");
if(2*l-h<=s||4*H/(q-1)<=s)throw Error("band consistency");
const sizes=[];
for(let u=2;u<=q;u*=2){
 const b=u-1;if(s*(q-u)+h*b>=4*H+l&&l*b<=B)sizes.push(u);
}
if(sizes.join()!=="4096,8192")throw Error(sizes);
for(let u of sizes){
 const b=u-1,N=q*(q/u-1),x=B-b*h,k=Math.floor(2*x/N);
 const p4=m=>2*m*(q-2*m)*(q-u)/q;
 const S=k*(2*x-N*(k+1)/2);
 if(2*Math.floor(2*(B-b*l)/N)>=b||p4(h)-p4(l)>=-4*b*(h-l)||4*b*x-4*S-b*p4(h)>=0)throw Error("rectangle");
}

if(floor(17,268407502)!==1073675335)throw Error('floor');
```
