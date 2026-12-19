# K2,5 has minimal bond-unit field degree four

The [degree-at-most-three exclusion](https://github.com/eliottcassidy2000/math/blob/e55aaa6e9f83fba440eb4cc15a8178cbe2e90f7b/research/k25-cubic-bond-unit-obstruction-complete-menu.md) is sharp. Use t^4−t³−3t²+t+1=0 in the discriminant-725 quartic. Give one hub charge 1 and the five leaves the following charges, in basis (1,t,t²,t³):
```
(21,−23,−15,10)
(−10,12,7,−5)
(−9,9,6,−4)
(−9,9,6,−4)
(5,−7,−4,3)
```
Balance the other hub with (1,0,0,0). Every leaf is a unit, and 1 plus the sum of any subset of leaves is a unit. Those are exactly the bonds, up to complementation. In particular the witness gives an upper bound independently of any exceptional-unit completeness result.

Within this *particular quartic*, five leaves are optimal. Reuse the [complete 162-element menu and exact norm routines](https://github.com/eliottcassidy2000/math/blob/d9b4a13ca66fd6b41e82349c8a2013ec7fdc2356/research/lenstra-discriminant-725-exact-ten-and-affine-packs.md), using its published count as the completeness input. Normalize one hub to 1. Let V be the negatives of all exceptional units. Enumerate unordered leaf multisets, retaining repetitions, and reject an extension if it creates any nonunit shifted sum. After 0 through 6 leaves the numbers are 1,162,2932,5848,1800,184,0. Thus K2,6 cannot work in this ring; other quartic fields are not excluded.

## Witness check (standalone JavaScript)
```js
const B=[[21,-23,-15,10],[-10,12,7,-5],[-9,9,6,-4],[-9,9,6,-4],[5,-7,-4,3]].map(v=>v.map(BigInt));
const sh=([a,b,c,d])=>[-d,a-d,b+3n*d,c+d];
const det=M=>M.length===1?M[0][0]:M[0].reduce((s,a,j)=>s+BigInt((-1)**j)*a*det(M.slice(1).map(r=>r.filter((_,k)=>j!==k))),0n);
const ok=x=>{let d=det([x,sh(x),sh(sh(x)),sh(sh(sh(x)))]);return d===1n||d===-1n;};
if(!B.every(ok))throw Error("leaf");
for(let m=0;m<32;m++){
 let x=[1n,0n,0n,0n];
 for(let i=0;i<5;i++)if(m>>i&1)x=x.map((a,j)=>a+B[i][j]);
 if(!ok(x))throw Error("shore "+m);
}
```

## Complete-menu replay

Append to the prior menu verifier immediately after it has computed U (the complete list of exceptional units), O=(1,0,0,0), and the function unit:
```js
const V=U.map(x=>x.map(a=>-a)), C=[0,0,0,0,0,0,0];
const memo=new Map();
const add=(x,y)=>x.map((a,i)=>a+y[i]);
function ok(x){const k=x.join();if(!memo.has(k))memo.set(k,unit(x));return memo.get(k);}
function visit(j,S,n){
 C[n]++;
 for(let i=j;i<V.length;i++){
  const T=[];
  for(const s of S){const a=add(s,V[i]);if(!ok(a))break;T.push(a);}
  if(T.length===S.length)visit(i,S.concat(T),n+1);
 }
}
visit(0,[O],0);
if(C.join()!=="1,162,2932,5848,1800,184,0")throw Error(C);
```

The same 162-unit bank answers two different questions. A cycle reads pairwise differences of ordered boundary points; K2,b reads a translated Boolean cube of subset sums. Testing only edges of that cube is insufficient. Retaining repeated weights is essential in the census; the displayed five-leaf witness uses a repeat. The result is about signed units at finite places, not positive marks or Frobenius descent.
