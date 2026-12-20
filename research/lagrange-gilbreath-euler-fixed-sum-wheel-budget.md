# Fixed-sum budget for the two-ended full Euler seam

The [independent endpoint fence](https://github.com/eliottcassidy2000/math/blob/35d94855b51b4704906e458495578f180ad811a9/research/hadamard-gilbreath-two-ended-euler-fold-fence.md) investigates x and y separately on the 38 half-gaps shared by the two actual Euler cuts. This note asks what happens if the *combined* endpoint half-gap budget S=x+y is prescribed. The actual endpoints (8,8) have S=16. The other endpoint choices are synthetic.

## Fixed sum, and the effect of a wheel

Write A(x), B(y) for the left and right single-ended folds. The two-ended apex is |A(x)−B(y)|.

* **Unmarked controls:** a binary apex is possible exactly at budgets S≥53. The first is (x,y)=(1,52) with apex 1. Exact zero is possible at every even S≥54 and at no odd S. For S≥280, there is exactly one successful split at even S and exactly two at odd S.
* **Keep the two mod-60 endpoint residues:** both half-gaps satisfy x≡y≡8 mod 30. A binary apex is then necessarily zero. It is possible at *exactly seven* budgets, S=76,106,136,166,196,226,256. In each case the only successful split is (S−68,68). This improves a first-cap threshold to a complete classification: giving a sufficiently large compatible budget never helps.
* More precisely, let S=16+30t. The minimum at t=0,1 is 12; at t=2,…,8 it is 0; at t=9 it is 14. For t≥10 it is 10 at even t and 20 at odd t.

## Proof and finite certificate

Every absolute-difference fold changes by one between successive integer arguments and respects parity up to a fixed additive constant. Consequently on the line x+y=S the apex moves by at most two per step and has constant parity. Its attainable values form a complete progression in that parity class. For this core the parity is S mod 2.

In general, for fold lists with sums a,b, the tails are A(x)=x−a for x≥a and B(y)=y−b for y≥b. Also x+A(x)≤a for x≤a, by the 1-Lipschitz property and A(a)=0, and similarly y+B(y)≤b for y≤b. At S≥a+b+2, a below-tail endpoint therefore forces the apex to be at least two. Both endpoints in their tails give |2x−S−a+b|. In this case a=204 and b=74. The tail formula proves the eventual one/two split count; the exact code below covers all smaller budgets.

On the wheel, a short left endpoint is one of 8,38,…,188, on which A=0. The short right endpoints are 8,38,68, giving B=12,12,0. Every long left endpoint is ≥218 and hence A≥14, ruling out equality with a short right endpoint. A long right endpoint is ≥98 and hence B≥24, so it cannot match a short left endpoint. With both long, A−B=x−y−130 cannot vanish mod 30. This proves the complete seven-budget list. For t≥10, choosing both endpoints long gives A−B=60i−30t−130 for x=8+30i; the nearest legal i gives respectively −10 or 20. These choices lie in 7≤i≤t−3. Mixed short/long controls have differences at least S−272 (right short) or S−262 (left short), both larger than 20. The remaining small budgets check in the replay.

This concerns an exact integer control problem at a fixed core, not a new prime interval or a solution at the prime-2 wall. It complements the [linked-height analysis](https://github.com/eliottcassidy2000/math/blob/237df4fea0270e4601af550ce8c334c568f9afaa/research/weil-gilbreath-fixed-core-all-endpoint-cooling-chambers.md), where the two ends share one control.

```js
const {L,R}={"L":[27,24,17,11,11,9,6,4,4,4,3,2,1,1,13,12,0,0,4,2,0,2,14,13,2,1,1,0,1,0,5,4,1,1,2,2,0,0],"R":[9,4,6,4,4,3,1,0,2,1,1,1,1,1,0,1,0,1,0,0,0,0,1,23,0,0,0,2,1,0,1,3,0,1,0,2,0,0]};
const f=(a,x)=>a.reduce((v,h)=>Math.abs(v-h),x);
for(let S=2;S<=400;S++){
  let count=0, lo=Infinity;
  const values=new Set;
  for(let x=1;x<S;x++){
    const a=Math.abs(f(L,x)-f(R,S-x));values.add(a);
    if(a<=1)count++;
  }
  if((count>0)!==(S>=53)||S>=280&&count!==(1+S%2))throw Error("free split "+S);
  if(values.size!==(Math.max(...values)-Math.min(...values))/2+1)throw Error("progression");
  if(S%30===16){
    const t=(S-16)/30;
    for(let x=8;x<S;x+=30)lo=Math.min(lo,Math.abs(f(L,x)-f(R,S-x)));
    const wanted=t<2?12:t<=8?0:t===9?14:t%2?20:10;
    if(lo!==wanted)throw Error("wheel split "+S);
  }
}
```
