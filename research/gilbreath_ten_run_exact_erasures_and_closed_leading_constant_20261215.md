# Ten runs: exact two-batch erasure budget and a closed coefficient for every order

Use the [exact two-batch arc formula](https://github.com/eliottcassidy2000/each-problem/blob/84394a1b27a550246d697ae40ff3196765262bd6/research/euclid-circular-two-batch-pure-erasures-all-orders-20261215.md) for 2r alternating circular runs, repeated interval reports, s marked erasures and no lies. Put D=s+1. At **ten** runs the exact total is
```
ceil(9D/5) + 1_{D=1 or 3}.
```
For other D, open with D−1 reports when D≡1 or 3 mod 5, and D otherwise, distributed by the balanced diametric word. Thus the corrected 9/5 coefficient is attained with only integer rounding except at the two smallest exceptions.

Indeed the one- and three-interior-boundary terms give respectively D+4t/5 and 2D−t/5 as continuous lower bounds on the total at opening size t. Their maximum is minimized at t=D. The two- and four-boundary terms are dominated pointwise by the preceding odd-boundary terms, including integer rounding. Substitution of the two listed opening sizes into the remaining terms proves attainment: for D≥6 the D−1 opening has all-erased tail at most five, which the one-boundary term already covers. For D=2 or 4 the t=D opening suffices. At D=1 opening one gives cost three and a two-read budget fails the exact formula; at D=3 opening two gives seven, while a total of six would force t≤3 by the one-boundary term and each t=0,1,2,3 fails.

## Closed leading coefficient at 2r runs

Set a=floor((1+sqrt(8r+1))/4). For r≥2 the coefficient of D is
```
r=2: 4/3
r=3: 3/2
r=7: 91/43
otherwise: (r+2a(a+1))/(4a+1).
```
The distinction at seven half-runs is real: the all-erased branch moves the optimum away from the neighboring-arc intersection.

To see this, write x=t/D. In the [continuous envelope](https://github.com/eliottcassidy2000/math/blob/50a0641481c78b8d6bc8a5542560f6647b9862a3/research/gilbreath-all-circular-orders-two-batch-erasure-asymptotic.md), the even-length interior terms can be dropped. Besides the opening cost x and the all-erased line r−(r−1)x, the remaining lines are
```
L_j(x)=j+[1−j(2j−1)/r]x,   j=1,...,floor(r/2).
```
Consecutive lines meet at r/(4j+1), decreasing in j, so no intermediate line can skip over a neighboring transition. The last nonnegative slope is indexed by a. Ignoring the all-erased branch, the minimum occurs at the meeting of a and a+1 (or along the adjacent plateau if the slope is zero); the value is the displayed fraction. For r≥9 that meeting is at x≥1, so all-erased does not raise it. For r=4,5,8 direct evaluation also leaves it unchanged. At r=6, take x=1 on the zero-slope plateau of L₂. At r=7 the active increasing line is L₂=2+x/7, and the decreasing all-erased line 7−6x meets it at x=35/43, inside L₂'s active interval [7/9,7/5]. For r=2,3 only L₁ exists; intersect it with the all-erased line. This evaluates the leading minimization, not the integer rounding for arbitrary r.

## Fourteen runs: the whole integer progression

The exact fourteen-run budget is **ceil(91D/43)** for every D≥2; D=1 costs 4 instead of 3. This extends the [exact divisible-by-43 progression](https://github.com/eliottcassidy2000/math/blob/dd3a608f2d0dd8803ddd18b536e1908ef2cf8100/research/ramanujan_circular_erasure_two_batch_closed_coefficient.md).

Use the exact arc formula to check D=2,…,44, one full set of residues mod 43. Now replace (D,t) by (D+43,t+35). Because 35 is divisible by 7, all arc floors translate exactly. The affine components of the total (opening only, all erased, and the six arc lengths) increase by respectively
```
35; 91; 73, 68, 91, 81, 89, 74.
```
Thus the maximum increases by at most 91, and the continuous lower bound increases by exactly 91 before rounding. An attaining opening at any base value yields an attaining opening for every value in its progression. The separate D=1 value follows directly from the same formula.

This translation works at every order: pick a rational minimizing opening ratio x, then a period P with H=xP divisible by r. Shift D by P and the opening by H. Each affine component grows by at most P times the leading coefficient, since that is exactly the largest slope in the chosen direction. If P makes that leading increment integral, the gap above the rounded leading bound cannot increase along those progressions. In particular a finite period of exact rounded values extends indefinitely, without reoptimizing each budget.

This is finite report complexity, not a conclusion about the prime wall.

```js
function F(r,t,D){
 let mx=Math.max(0,r*(D-t));
 for(let j=1;j<r;j++)mx=Math.max(mx,Math.ceil(j/2)*(D-Math.floor(j*t/r)));
 return t+mx;
}
for(let D=1;D<=180;D++){
 let best=Infinity;
 for(let t=0;t<=5*D;t++)best=Math.min(best,F(5,t,D));
 const want=Math.ceil(9*D/5)+Number(D===1||D===3);
 const t=D===1?1:D===3?2:(D%5===1||D%5===3)?D-1:D;
 if(F(5,t,D)!==want)throw Error([D,t]);
 if(best!==want)throw Error([D,best,want]);
}
function leading(r){
 const H=[[0,1],[r,1-r]];
 for(let j=1;j<r;j++)H.push([Math.ceil(j/2),1-Math.ceil(j/2)*j/r]);
 let best=r;
 for(const [a,b] of H)for(const [c,d] of H)if(b!==d){
  const x=(c-a)/(b-d);if(x>=0)best=Math.min(best,Math.max(...H.map(([u,v])=>u+v*x)));
 }
 return best;
}
for(let r=2;r<=55;r++){
 const a=Math.floor((1+Math.sqrt(8*r+1))/4);
 const want=r===2?4/3:r===3?3/2:r===7?91/43:(r+2*a*(a+1))/(4*a+1);
 if(Math.abs(leading(r)-want)>1e-10)throw Error([r,leading(r),want]);
}
for(let D=1;D<=44;D++){
 let best=Infinity;
 for(let t=0;t<=7*D;t++)best=Math.min(best,F(7,t,D));
 const want=Math.ceil(91*D/43)+Number(D===1);
 if(best!==want)throw Error([D,best,want]);
}
console.log("checked exact ten- and fourteen-run budgets and general leading coefficient");
```
