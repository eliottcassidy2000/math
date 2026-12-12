# Height-six ancestry keeps only the comparison bits it can spend

The [two independent time banks](https://github.com/eliottcassidy2000/math/commit/311e88fd1a7e571122eb5f4884c3efeba1280318) count the enabled comparison schedule. Keep the arithmetic outcomes, but only where a high branch could still reach the target. There are two exact ways to do this: a bounded ancestry budget and a context-dependent residue read. Neither assumes comparison outcomes are independent.

## A high node has one parent and carries a budget

In an absolute-difference triangle with raw values in [0,K], fix H with 2H>K. A node of value at least H has exactly one parent of value at least H. Two values below H cannot produce it, and two values at least H differ by at most K-H<H. Its high parent loses exactly the value of the other parent. Thus every high node has a unique high ancestor at each earlier row. It is the raw ancestor's value minus the sum of its low siblings. In particular along any lineage ending at height at least H the sum of all low siblings is at most K-H. The lineage can split forward but cannot rejoin; distinct parents can never merge into a high child.

At ordinary gap cap 18 the half-gap bound is 9, and from row one it is at most 8 (the raw half-gaps are positive). At target 6 there are at most three units of spend altogether and at most **two** from row one onward. After row one the only sequences of positive tolls are the empty sequence, (1), (2), or (1,1), and the two positions need not be adjacent. All other contacts on a successful lineage are actual zeros, i.e. equality in the row immediately below the contact.

## An exact on-demand bit reader

Take a modulus M>K-H, keep every row modulo M, and mark the exact high values at the raw row. At any potential high child, first check that just one parent is currently marked high; call its value v. Let r be the residue of its low partner. If r>v-H, discard the child. Otherwise the child survives if and only if the low partner is exactly r. This last question needs a single bit and only when r+M<H (otherwise that is already the only low lift). Positive high values of surviving children are exactly v-r. The same query is shared when a low cell is used from both sides.

For H=6 and M=4, it follows that **the third bit is ever queried only at low-side residues 0 or 1 adjacent to a candidate high parent**. The query is literally whether that partner is less than 4. A low residue 2 or 3 cannot hide a second lift below 6. This is a reduced reader for the high part of the entire triangle: it gives exact high values or proves their absence. It is not an assertion that the queried third bits always permit or always veto an extension for prime windows.

## Parity alone has an exact and misleadingly cheap path law

For comparison, allow arbitrary ancestral paths and charge a sibling 1 when it is odd, 0 otherwise, ignoring its magnitude and the eligibility of the starting mark. If the apex is odd the minimum cost is zero: follow an odd parent and its sibling is always even. If the apex is even, the minimum is zero for the all-even raw row and **exactly one for every other raw parity word**. For the upper bound, keep descending through a nonzero subcone with even apex until a pair of odd parents is encountered. Pay once, then follow the zero-cost odd path. For necessity, a zero-cost path to an even apex would anchor every lower row at one zero. An all-zero upper row forces the row below to be constant, and the zero anchor forces that constant to be zero. Induct all the way to the raw row. This shows why a bare minimum-parity path can look uniformly cheap at any depth; the magnitude/equality query in the previous rule is the additional input.

## The extra query is essential on literal prime blocks

The consecutive prime blocks (4703,4721,4723,4729) and (6229,6247,6257,6263) have half-gap triangles
```
(9,1,3) -> (8,2) -> 6
(9,5,3) -> (4,2) -> 2.
```
The exact high marks on the raw row are identical (only the leading 9). The **entire** triangles agree modulo four, not just their parity phase. The one different necessary query is whether the first partner is 1 or 5. Thus even retaining the whole second-bit spacetime picture and the same initial high mark does not resolve the high apex without this comparison. An implementation can attach the one extra tag to that shared low cell rather than open every third bit.

The replay verifies the reader on all 66,429 positive words of lengths one through five over 1..9 and checks both prime blocks directly.

```js
function rows(a){
 let L=[a];while(a.length>1){a=a.slice(1).map((x,i)=>Math.abs(x-a[i]));L.push(a);}
 return L;
}
function recover(modRows,roots,readLow,H=6,M=4){
 let high=roots.slice();
 for(let k=0;k+1<modRows.length;k++){
  const next=Array(high.length-1).fill(null), cache=new Map();
  for(let i=0;i<next.length;i++){
   const x=high[i],y=high[i+1];if((x===null)===(y===null))continue;
   const j=x===null?i:i+1,v=x===null?y:x,r=modRows[k][j],budget=v-H;
   if(r>budget)continue;
   if(r+M<H){
    if(!cache.has(j))cache.set(j,readLow(k,j));
    if(!cache.get(j))continue;
   }
   next[i]=v-r;
  }
  high=next;
 }
 return high[0];
}
const C={};for(let n=1;n<=5;n++)for(let k=0;k<9**n;k++){
 const a=Array.from({length:n},(_,i)=>1+Math.floor(k/9**i)%9), L=rows(a);
 let seen=0,ans=recover(L.map(a=>a.map(x=>x%4)),a.map(x=>x>=6?x:null),(i,j)=>{seen++;return L[i][j]<4});
 const y=L.at(-1)[0];if(ans!==(y>=6?y:null))throw Error(a);
 C[n]??=[0,0,0];C[n][0]++;C[n][1]=Math.max(C[n][1],seen);if(y>=6)C[n][2]++;
}
const blocks=[[4703,4721,4723,4729],[6229,6247,6257,6263]];
const prime=x=>x>1&&!Array.from({length:Math.floor(Math.sqrt(x))-1},(_,i)=>i+2).some(q=>x%q===0);
const Q=blocks.map(b=>{const x=Array.from({length:b.at(-1)-b[0]+1},(_,i)=>i+b[0]).filter(prime);if(x.join()!==b.join())throw Error("not consecutive");return rows(b.slice(1).map((x,i)=>(x-b[i])/2));});
if(JSON.stringify(Q.map(q=>q.map(x=>x.map(v=>v%4)))[0])!==JSON.stringify(Q.map(q=>q.map(x=>x.map(v=>v%4)))[1]))throw Error("residue mismatch");

console.log({C,Q});
```
