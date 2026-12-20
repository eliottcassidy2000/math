# A 7 + 13 − 1 sign split of the 19-guard Brier repair

Starting from the [24 fixed-base optimal repairs](https://github.com/eliottcassidy2000/math/blob/38fa2ed7d7ba18f46363f742c69eea85ea4b6b20/research/brier240-fixed-template-global-nineteen-guard-optimum.md), the total optimum masks a strong directional asymmetry. On each of these completed assignments:
- For k·2^n−1, the unique minimal sub-bank has seven primes: 3, 5, 17, 241, 257, 97, 673.
- For k·2^n+1, the unique minimal sub-bank has thirteen: 3, 7, 31, 11, 13, 151, 41, 331, 61, 1321, 4562284561 and the two selected terminal primes.
- Their intersection is exactly {3}. Thus their union has 19 primes, without using a tradeoff between the two sign optima. Here a minimal sub-bank is minimal by inclusion as well as cardinality.

The seven minus-sign rows have four phase choices, the thirteen plus-sign rows have six. Every pair of choices combines: **4×6 is a Cartesian product of the two unique one-sided sub-banks**. This is stronger than counting the assignments alone; it identifies where the choices are independent. The only shared prime, 3, imposes the very same coefficient congruence on both sides (k≡1 mod 3). No claim is made about other Riesel or Sierpiński banks or changing the old phases.

For each sign, a prime that covers an exclusive phase in the full bank must remain in every sub-bank. The finite certificate shows these exclusive primes alone already cover every phase, so there are no other minimal sub-banks. On the minus side each of its four minimal profiles has 235 phases hit once and 5 hit twice. On the plus side four profiles have multiplicity histogram (146,86,8) and two have (148,84,8), in bins 1,2,3. These are histograms of the **minimal one-sided sub-banks**, not of all divisors in the 19-guard coefficient progression.

## Direct replay

Rows are [prime, exponent order, minus phase, plus phase]; null means inactive.
```js
const A=[[3,2,0,1],[7,3,null,1],[5,4,1,3],[31,5,null,2],[17,8,3,7],
 [11,10,5,0],[13,12,8,2],[151,15,null,9],[41,20,18,8],[241,24,7,19],
 [331,30,21,6],[61,60,26,56],[1321,60,14,44],[4562284561,120,78,18]];
const B=[[4278255361,80],[394783681,240],[46908728641,240]];
const mod=(x,d)=>(x%d+d)%d, P=(p,d,e)=>[p,d,e,mod(e+d/2,d)];
const L=new Map(),R=new Map(),J=new Set();
const hits=(rows,s,e)=>rows.filter(r=>r[s]!==null&&e%r[1]===r[s]);
function half(rows,s){
 const full=Array.from({length:240},(_,e)=>hits(rows,s,e));
 const M=new Set(full.filter(x=>x.length===1).map(x=>x[0][0]));
 const own=rows.filter(x=>M.has(x[0]));
 const hist=[0,0,0,0];
 for(let e=0;e<240;e++)hist[hits(own,s,e).length]++;
 if(hist[0])throw Error("missing phase");
 return [own,JSON.stringify(own.map(r=>[r[0],r[1],r[s]])),hist.slice(1)];
}
for(const r of [7,15])for(const f of [0,1]){
 const a=r===7?[15,47]:[23,39];if(f)a.reverse();
 for(let i=0;i<3;i++)for(let j=0;j<3;j++)if(i!==j){
  const rows=A.concat([P(257,16,r),P(97,48,a[0]),P(673,48,a[1])],
   [[i,78],[j,198]].map(([k,h])=>P(...B[k],mod(h-B[k][1]/2,B[k][1]))));
  const [l,lk,lh]=half(rows,2),[m,mk,mh]=half(rows,3);
  if(l.length!==7||m.length!==13||l.filter(x=>m.includes(x)).map(x=>x[0]).join()!=="3")
   throw Error("sign split");
  L.set(lk,lh);R.set(mk,mh);J.add(JSON.stringify([lk,mk]));
 }
}
if(L.size!==4||R.size!==6||J.size!==L.size*R.size||
 [...L.values()].some(x=>String(x)!=="235,5,0")||
 [...R.values()].map(x=>String(x)).sort().join(";")!==
 ["146,86,8","146,86,8","146,86,8","146,86,8","148,84,8","148,84,8"].sort().join(";"))
 throw Error("profile count");
```
