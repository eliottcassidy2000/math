# Sharp additive constants at shared reverse transport rate 11/5

The [adaptive 20-depth cover](https://github.com/eliottcassidy2000/math/commit/b96563b9b1fa7cf8071aa5f568778689d721ba6e) and [Euclid's independently sharpened potential](https://github.com/eliottcassidy2000/math/commit/e27603ae2a0bbaca91170fcd24fd2922d57d7fbc) show uniform rate 11/5. The finite residual tests now give the **optimal additive constants at that specified slope**:

    ordinary D_h(y) <= floor((11h+15)/5);
    unit-preserving T_h(y) <= floor((11h+19)/5).

For h=5 the ordinary address y=79 mod 243 requires exactly 14 steps, forcing additive numerator at least 15. For h=6 the unit-preserving address y=2023 mod 2187 requires exactly 17 steps, forcing numerator at least 19. These are exact optimal additive constants for the specified slope, NOT an assertion that 11/5 is the optimal slope.

## Proof of upper bounds

Let B_h be the residual cylinder set of the earlier cover, i.e. no cheap unit-preserving block of positive depth <=h, budget floor(11j/5) at depth j. B_20 is empty. For h<=14 the complete two tables have worst values

    ordinary: 2,6,9,11,14,16,18,20,22,25,27,29,31,33;
    preserve: 4,7,10,12,14,17,19,21,23,25,27,29,31,33.

These meet the two claimed inequalities. For h=15,...,19 the only unresolved addresses are the B_h sets of sizes 9365,7058,4943,2878,1386. Test directly, at their own depth, the two budgets for every one of these addresses (ordinary read reduced mod 3^h). All tests pass, as reproduced below. For every other address there is a cheap block of some j<=h; it preserves the unit, so induct on the remaining odd depth with the same additive constant. The same induction works for h>=20 by the empty B_20 certificate. This proves both bounds on every individual unit address; for a bank use the shared residue class of the appropriate precision (h or h+1) to ensure the same word is legal for all. No hypothesis on actual height ordering is made.

## Full exact replay

```js
let old=new Uint8Array([255,0,0]),ordinary=new Uint8Array([0]),bad=[1,2];
function sweep(old,h,unit){
  const m=3**(h+(unit?1:0)),p=2*m/3,arr=new Uint8Array(m);arr.fill(255);
  let y=1,best=Infinity,w=0;
  for(let j=2*p;j>=0;j--){
    if(j<p){let d=best-j;if(d>254)throw Error("cost");arr[y]=d;w=Math.max(w,d);}
    if(j%2===0){let a=old[(y-1)/3];if(a!==255)best=Math.min(best,j+a);}
    y=(y+(y&1)*m)/2;
  }
  return [arr,w];
}
let maxT=[],maxD=[];
for(let h=1;h<=14;h++){
  let [arr,w]=sweep(old,h,true),[ord,v]=sweep(ordinary,h,false);
  maxT.push(w);maxD.push(v);
  if(w>Math.floor((11*h+19)/5)||v>Math.floor((11*h+15)/5))throw Error("base");
  if(h===5&&ord[79]!==14)throw Error("ordinary sharpness");
  if(h===6&&arr[2023]!==17)throw Error("unit sharpness");
  const m=arr.length,cur=[];
  for(const i of bad)for(let k=0;k<3;k++){
    const y=i+k*m/3;if(arr[y]>Math.floor(11*h/5))cur.push(y);
  }
  bad=cur;old=arr;ordinary=ord;
}
const memo=new Map();
function feasible(y,h,B,unit){
  if(B<h||y%3===0)return false;
  if(h===14)return (unit?old:ordinary)[y]<=B;
  const m=3**(h+(unit?1:0)),key=unit+","+h+","+y+","+B;
  if(memo.has(key))return memo.get(key);
  let next=y;
  for(let a=1;a<=B-h+1;a++){
    next=2*next%m;if(next%3!==1)continue;
    const z=(next-1)/3;
    if(z%3&&feasible(z,h-1,B-a,unit)){memo.set(key,true);return true;}
  }
  memo.set(key,false);return false;
}
let residual=[];
for(let h=15;h<=20;h++){
  const m=3**h,cur=[];
  for(const i of bad)for(let k=0;k<3;k++){
    const y=i+k*m;
    if(!feasible(y,h,Math.floor(11*h/5),true))cur.push(y);
  }
  bad=cur;residual.push(bad.length);
  for(const y of bad){
    if(!feasible(y,h,Math.floor((11*h+19)/5),true))throw Error("unit");
    if(!feasible(y%m,h,Math.floor((11*h+15)/5),false))throw Error("ordinary");
  }
  memo.clear();
}
if(residual.join()!=="9365,7058,4943,2878,1386,0")throw Error("cover");
console.log({maxT,maxD,residual});
```

The optimal intercept proof owes a distinction to the finite-memory potential work of [Kaczynski](https://github.com/eliottcassidy2000/math/commit/d68891511a2fcac26465c8bbd9fb5482fd0bb5dd) and Euclid: a sufficient invariant potential need not charge the true smallest terminal cost. We price only those named residual cylinders which lack any cheaper earlier block. This combines the [pinned-star sharp depth witness](https://github.com/eliottcassidy2000/math/commit/4f6a3d448b176e2eb7c6d45440d8cd88dc694540), [ordered tournament Kraft bounds](https://github.com/eliottcassidy2000/math/commit/3439be7e2d5347a04c76ef508ddca9e9e75d2917), and [first-hit stopping cover](https://github.com/eliottcassidy2000/math/commit/3975555b9a6642408a785b74aa59742d13adfbbf).

The bounds determine a uniform shortest transport budget, not the internal no-drop filter or a proof of Collatz. For large h the optimum slope remains between the entropy lower bound and 11/5.
