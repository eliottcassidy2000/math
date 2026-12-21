# Pin the newly completed fixed-phase theta row

The [actual fixed-phase theta](https://github.com/eliottcassidy2000/math/blob/28d2853e511ed74d3a59aee4b91c882fbfd3b7cb/research/cauchy-gilbreath-actual-fixed-phase-theta-three-torsion.md) now gives three verified upper roots in phase 271. Pin all three as integers:
```
127405557782851, 308138266721941, 118168431421.
```
For the three lower roots use those same roots plus a common shift
```
d = 249915986047097370 + 757887406446280110 n.
```
This preserves phase 271 in all six cells, enforces **integer** additive placement, and guards every omitted lower position. The remaining 33 affine prime forms are admissible. This combines the actual all-phase-independent realizations with [Littlewood's pinned-translation method](https://github.com/eliottcassidy2000/math/blob/824e29e21afeb3181aa08052c2833c4b8b87bced/research/littlewood-gilbreath-prime-theta-pinned-top-row-common-translation.md), whose original version pinned a mixed-phase row. The 33-form completion remains conditional on Dickson; no completing integer shift is claimed.

In the fixed-phase pinned row, the sharp guard ceiling is 53. At that ceiling the minimum is eleven guard primes above 5, including the guards already in the wheel. Oddly, replacing just the second fixed-phase upper root by its previously verified mixed-phase occurrence 257042109091 *improves* the optimum to 43. If only the first root is replaced, the optimum instead worsens to 53 and needs twelve. Replacing the second by 428961835531 makes mod 13 inadmissible regardless of the two available first roots. The counts below separate arithmetic compatibility of the actual roots from the fact that they give the same local tapes.

Exact replay:
```js
const words=["5423453436","5423615436","5423435436"],
 T=words.map(w=>{let a=[0];for(const c of w)a.push(a.at(-1)+2*+c);return a;}),
 P=[7,11,13,17,19,23,29,31,37,41,43,47,53],Z=Array.from({length:79},(_,i)=>i), bit=i=>1n<<BigInt(i);
function profile(X){
 const K=T.flatMap((v,j)=>v.map(x=>X[j]+x)),
 H=T.flatMap((v,j)=>Z.filter(x=>!v.includes(x)).map(x=>X[j]+x)).filter(x=>[2,3,5].every(p=>x%p));
 const legal=p=>Array.from({length:p},(_,r)=>r).filter(r=>K.every(x=>(x+r)%p));
 if(!legal(13).length)return [0,0];
 for(const p of [2,3,5])if(legal(p).join()!=="0")throw Error("wheel");
 const R=P.flatMap((p,i)=>legal(p).map(r=>[i,H.reduce((s,x,j)=>s|((x+r)%p===0?bit(j):0n),0n)]).filter(x=>x[1]));
 for(const cap of P){const C=H.map((_,j)=>R.filter(a=>P[a[0]]<=cap&&(a[1]&bit(j))));if(C.some(a=>!a.length))continue;
   let best=99;const seen=new Set();
   function visit(U,B,k){
    if(!U){best=Math.min(best,k);return;}if(k>=best-1)return;
    const key=U+":"+B;if(seen.has(key))return;seen.add(key);
    let L=null;for(let i=0;i<H.length;i++)if(U&bit(i)){let J=C[i].filter(a=>!(B&(1<<a[0])));if(!J.length)return;if(!L||J.length<L.length)L=J;}
    for(const a of L)visit(U&~a[1],B|(1<<a[0]),k+1);
   }visit(bit(H.length)-1n,0,0);if(best<99)return [cap,best];
 }return null;
}
const x=1205491353271,y=127405557782851,z=118168431421,
 a=257042109091,b=308138266721941,c=428961835531;
if(JSON.stringify([profile([x,a,z]),profile([x,b,z]),profile([x,c,z]),profile([y,a,z]),profile([y,b,z]),profile([y,c,z])])!=="[[47,11],[53,12],[0,0],[43,11],[53,11],[0,0]]")throw Error("guard frontier");

const X=[y,b,z],d=249915986047097370n,M=757887406446280110n,
 W=[[2,0],[3,0],[5,0],[7,0],[11,0],[13,0],[17,0],[19,0],[23,10],[29,12],[31,0],[37,0],[41,38],[47,40],[53,30]];
if(W.reduce((m,[p])=>m*BigInt(p),1n)!==M || W.some(([p,r])=>d%BigInt(p)!==BigInt(r)))throw Error("CRT");
T.forEach((v,j)=>Z.forEach(i=>{
 const hit=W.some(([p,r])=>(X[j]+i+r)%p===0);
 if(hit===v.includes(i))throw Error("guard classification");
}));
if(W.slice(0,5).some(([p,r])=>r!==0))throw Error("phase");
```
Every p≤33 divides M. At each such prime (and every other guard prime) the progression avoids all retained residues. At a prime not dividing M there are at most 33 forbidden roots, so no such prime obstructs admissibility. For n≥0 all omitted terms exceed every guard prime, hence are composite.
