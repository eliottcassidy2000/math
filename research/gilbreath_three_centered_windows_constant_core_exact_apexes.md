# Three centered windows with a constant shared block: exact apexes, not just screens

The [centered-screen compatibility result](https://github.com/eliottcassidy2000/math/blob/375f6feeee72c0c7a9e1526ef99dd2b92f984a51/research/gilbreath_centered_neighbor_screens_exact_compatibility_without_crt_search.md) gives an exact intersection test when the common block is nonconstant and a synthetic counterexample when the three-window common block is constant. On that latter branch, the **actual three apexes** can all be computed from five heights.

Take three consecutive windows of length d+1 (depth d≥2). Their union has length d+3. Write it
```
(a,b, c,c,...,c, f,z)
```
with d−1 copies of c. Put B=|b−c|, D=|f−c| and F_h(x)=|x−h|. The apexes, left to right, are exactly
```
(F_B^(d−1)(|a−b|),  |B−D|,  F_D^(d−1)(|z−f|)).
```
At the first difference the left window starts with (|a−b|,B) and is zero to the right, so its second entry is the fixed driver B until the final fold. Reflect the right window for the same argument. In the middle window the only possibly nonzero first-fold entries are B and D at opposite ends; they remain untouched until they meet at the last fold. This includes d=2, when they meet immediately. For h>0, to compute F_h^m(x), first apply subtraction l=min(m,max(0,ceil(x/h)−1)) times. If any steps remain, the value is now in [0,h], where F_h is an involution; use the parity of the remaining steps. If h=0, do nothing. Thus the formula uses constant arithmetic once the shared-block test passes, without replaying a cone.

## Actual prime examples

- The consecutive prime window from 91,837 to 91,921 has half-gaps (2,13,3,18,6). Its depth-two screens are {1,3,5,7,9,11}, {5,15}, {3,9,15}. They intersect pairwise but have no common point, matching the synthetic failure mode on actual primes. The actual apexes are (1,5,3).
- The consecutive window from 2,269 to 2,309 has half-gaps (2,4,3,3,2,6). At depth three, all three screens allow 0 and 2, but the exact formula returns (0,0,2), not a common apex.
- Across the odd-prime half-gaps below 100,000, the test covers 10,058 constant-core triples at depths 2–36 (none beyond depth 4). Direct replay agrees in all cases. There were 1,599 with a common screen value but no common actual apex, and one pairwise-but-not-jointly-compatible screen triple.

The [two-rail budget](https://github.com/eliottcassidy2000/math/blob/f5a7cc9e30b65cbe12509255fdfe1c44d8728c34/research/weil_gilbreath_actual_penultimate_rail_prefix_budget.md) suggested using a driver rather than the whole cone; the [top-height hull](https://github.com/eliottcassidy2000/math/blob/0cbbfd978cc4e2b30acbd5da92372b6073ccdef7/research/gilbreath_top_height_binary_hull_exact_cooling_law.md) supplies the complementary lesson that actual hull constraints matter; and the [joint witness atlas](https://github.com/eliottcassidy2000/abstract-structures/blob/b3ed2da47bea70df8d6dd243576c5e247bf0e2cb/abstract-concepts/mixed-witt-return-ambiguity-and-joint-height.md) distinguishes pairwise compatibility from a joint value. This only decides actual apexes for constant shared cores; the nonconstant branch's screen remains a necessary, not sufficient, constraint on the actual apexes.

```js
console.log((()=>{
const cap=100000,p=new Uint8Array(cap);for(let i=2;i*i<cap;i++)if(!p[i])for(let j=i*i;j<cap;j+=i)p[j]=1;
const P=[];for(let i=3;i<cap;i+=2)if(!p[i])P.push(i);const X=P.slice(1).map((x,i)=>(x-P[i])/2);
let Y=X,rows={};const gcd=(x,y)=>y?gcd(y,x%y):x;
const abs=Math.abs;
let example=null,ext=null;
function alt(u,v,m){if(v===0||m===0)return u;let h=Math.min(m,Math.max(0,Math.ceil(u/v)-1));u-=h*v;m-=h;return m%2?abs(u-v):u;}
for(let d=1;d<=36;d++){
 Y=Y.slice(1).map((x,i)=>abs(x-Y[i]));if(d<2)continue;
 let q={three:0,commonAllowed:0,actualEqual:0,commonOnly:0,missPairwise:0,variant:0};
 for(let i=0;i+2<Y.length;i++){
  let c=X[i+2];if(!X.slice(i+2,i+d+1).every(x=>x===c))continue;
  q.three++;
  let [a,b]=X.slice(i,i+2),f=X[i+d+1],z=X[i+d+2];
  let B=abs(b-c),D=abs(f-c),w=[alt(abs(a-b),B,d-1),abs(B-D),alt(abs(z-f),D,d-1)];
  if(w.some((x,j)=>x!==Y[i+j]))throw Error(JSON.stringify({w,have:Y.slice(i,i+3),d}));
  let screens=[];
  for(let j=0;j<3;j++){let g=0,W=X.slice(i+j,i+j+d+1),lo=Math.min(...W),hi=Math.max(...W);for(const x of W)g=gcd(g,x-lo);let S=[];if(g)for(let x=Y[i+j]%(2*g);x<=hi-lo;x+=2*g)S.push(x);else S=[0];screens.push(S);}
  let common=screens[0].some(x=>screens.every(s=>s.includes(x))),pairwise=screens.every((x,j)=>screens.every(y=>x.some(a=>y.includes(a)))),equal=w.every(x=>x===w[0]);
  if(common)q.commonAllowed++;if(equal)q.actualEqual++;
  if(common&&!equal){q.commonOnly++;if(!example&&d>=3)example={d,P:P.slice(i,i+d+4),X:X.slice(i,i+d+3),w,screens};}
  if(pairwise&&!common){q.missPairwise++;if(!ext)ext={d,P:P.slice(i,i+d+4),X:X.slice(i,i+d+3),w,screens};}
 }
 if(q.three)rows[d]=q;
}
return {rows,example,ext};
})());
```
