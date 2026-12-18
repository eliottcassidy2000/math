# The sixth square-mark reset cannot make its named landing below 1,140

[Riemann's sharp five-reset relaxation](https://github.com/eliottcassidy2000/math/blob/3d147dbb1698ed3e811869592aea9e6a91d77081/research/riemann-collatz-fourth-and-fifth-reset-sharp-8571.md) leaves a generic transition from lifted state 16114 to 10654. Both endpoint exponents are four. Its residues must move 1037→257 mod 1265 and 0→0 mod 7 on the **same word**. Such a transition cannot cost less than **1,140** in the price `25g+38h`, where g is the number of odd edges and h the number of halvings. This prices one landing, not all landings from that source.

Among 292,276 eligible valuation words, 37 match both residue transports. The combined local square tests mod **64 and 81** reject all 37. Both powers matter:
- At 32 and 81, the price-1123 word `[4,1,2,1,3,1,1,2,1,2,1,1,1]` survives. It fails mod 64.
- At 4096 and 27, the price-1010 word `[4,1,2,2,2,2,1,4,1,1]` survives. It fails mod 81.
- The first transport match, at price 922, is `[4,1,4,1,1,2,5,1]`. It already fails mod 16.

Thus (64,81) is the componentwise minimum on the rectangle of dyadic powers up to 4096 and ternary powers up to 81. Exhaustiveness uses the existing reset grammar: n=g+h≥24, first exponent 4, last exponent odd, g≥4, and h≥g+3. The last inequality gives price ≥31.5 n+19.5, so n≥36 is already too expensive. Any integer marked landing under the stated budget has a word in this census and must pass both local square equations. The modular failures suffice; the calculation does not verify a norm representative, produce a cycle, or exclude a cycle of unspecified shape.

This is the concrete Collatz counterpart to the [projective collision bank](https://github.com/eliottcassidy2000/numerology/blob/4d247a7816695d50ac6d1bd00fb0ffc157c527c8/atlas/first-25-projective-reduction-and-erasure-test.md): it matters **which word** each modulus rejects, not just the size of each survivor list. At fixed price, raising the ceiling for this edge may require splitting the generic reset so that the other destination phases do not inherit an unproved penalty.

## Replay

Use `pw` and `local` from the [base graph replay](https://github.com/eliottcassidy2000/math/blob/80636e93b264c30580ac500044fea1e78d0cec06/research/collatz-square-mark-mod7-breaks-the-530-face.md), then run:

```js

const M=8855,R=Array.from({length:30},(_,e)=>pw(e,M));const U=R.map(x=>{for(let i=1;i<M;i++)if(i*x%M===1)return i;});
const root=Array.from({length:8855},(_,i)=>i).find(i=>i%1265===1037&&i%7===0), target=Array.from({length:8855},(_,i)=>i).find(i=>i%1265===257&&i%7===0);
let rows=[],seen=0,min=1e9;
function dfs(x,a,g,w,price,n,gg){
 if(g===1){
 if(!(a&1))return;
 seen++;
 if((3*x+1)*U[a]%M!==target)return;
 const W=[...w,a], pass=[[9,3],[16,2],[32,2],[81,3],[4096,2]].map(([m,h])=>local(4,W,4,m,h));
 rows.push([price,W,pass]);if(pass.every(Boolean))min=Math.min(min,price);
 return;
 }
 for(let j=1;j<=a-g+1;j++)dfs((3*x+1)*U[j]%M,a-j,g-1,[...w,j],price,n,gg);
}
for(let n=24;n<=36;n++)for(let g=4;g<=(n-3)/2;g++){const price=25*g+38*(n-g);if(price>min||price>=1140)continue;dfs((3*root+1)*U[4]%M,n-g-4,g-1,[],price,n,g);}
if(seen!==292276 || rows.length!==37)throw Error("transport census");
const count=(p,q)=>rows.filter(([price,W])=>local(4,W,4,p,2)&&local(4,W,4,q,3)).length;
if(count(64,81)!==0 || count(32,81)!==1 || count(4096,27)!==1)throw Error("precision");
const left=rows.find(([p,W])=>local(4,W,4,32,2)&&local(4,W,4,81,3));
const lower=rows.find(([p,W])=>local(4,W,4,4096,2)&&local(4,W,4,27,3));
if(left[0]!==1123||lower[0]!==1010)throw Error("sharp words");
```
