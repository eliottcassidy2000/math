# Exact span 432 for the unscaled affine extreme-word repair

In [Hadamard's shift construction](https://github.com/eliottcassidy2000/math/blob/4516747a0ca02de3cd2da29483100e229d475f0e/research/hadamard-gilbreath-affine-shift-preserves-unscaled-triangle.md), start with sixteen gaps taking values 2 and 50, and add a common nonnegative even b. A hot word has an odd number c of short gaps and a depth-15 apex 48, unchanged by the shift. Among all such words admissible for every prime, the minimum span is **432**. Exactly 206 attain it; all have c=9 and b=4, hence gaps in {6,54}. One is
    6,6,54,54,6,6,6,54,54,6,6,54,6,54,6,54.
This minimizes the total span, rather than the shift with c fixed or the scale.

For any c the span is 800−48c+16b. To prove the minimum, it suffices to enumerate even b satisfying that expression ≤432, with no arbitrary shift cap: larger b already loses. The wheel is exact for this fixture because there are only 17 endpoints, and no larger prime can be covered. Odd c is exact because after the first difference the two extremes are 0 and 48 and the remaining updates on these values are XOR; the top binomial row 15 is all odd. The result allows any of the extreme words and imposes no inherited mod-5 or mod-13 condition before shifting.

```js
const ps=[2,3,5,7,11,13,17];
function ok(w,b,p){
 let z=0, m=1;
 for(const a of w){z=(z+a+b)%p; m|=1<<z;}
 return m!==(1<<p)-1;
}
let count=0;
for(let i=0;i<65536;i++){
 let c=0,w=[];
 for(let j=0;j<16;j++){const t=i>>j&1;c+=t;w.push(t?2:50);}
 if(!(c%2))continue;
 for(let b=0;800-48*c+16*b<=432;b+=2)
  if(ps.every(p=>ok(w,b,p))){
   if(800-48*c+16*b!==432||c!==9||b!==4)throw Error("different optimum");
   count++;
  }
}
if(count!==206)throw Error("count");
```

For the displayed example the endpoints relative to the start are 0,6,12,66,120,126,132,138,192,246,252,258,312,318,372,378,432. This is an all-wheel admissible pattern, not a claim of consecutive-prime realization or that 432 is optimal for other palettes.
