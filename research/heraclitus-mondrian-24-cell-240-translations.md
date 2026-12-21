# At most 240 translations from the regular 24-cell to the equal-volume tesseract

[Euler's nine-shift box wrap](https://github.com/eliottcassidy2000/math/blob/8d36f350484c5e17767c5cac6395e7423ca7e328/research/euler-mondrian-24-cell-nine-wrap-box-construction.md) sends the normalized 24-cell (P=\{|x_i|\le1,\sum|x_i|\le2\}) to box lengths (2,2,2,1) at corner (−1,−1,−1,0). It uses zero and the eight (±1,±1,±1,1). His twelve-shear estimate was 36,864 net translations. The unchanged solids admit an explicit **240** upper bound. This is a count of retained vectors, not necessarily the piece count or the minimum.

Use the [four-offset rectangle move](https://github.com/eliottcassidy2000/math/blob/3c0cbe658a64eaeb5d881cfd24fa667456b5211b/research/heraclitus-mondrian-voronoi-cube-explicit-71-72-translations.md#four-offsets-not-sixteen-for-each-planar-rectangle-step) with (t=2^{-1/4}>1/2), now on pairs (1,4),(2,4),(3,4). The four normalized net shifts are (0,0), (t−1,1), (t−1,1−1/t), (2t−1,2−1/t); multiply the first and second coordinates by the current widths 2 and (t^{-j}), with j=0,1,2. The successive output box widths are precisely the arrays W below. The last one is a tesseract (since (t^{-3}=2t)).

For each branch, pull each intermediate box back by the cumulative shift, intersect the coordinate intervals including [−1,1], and sum their distances to zero. A strictly positive-length box intersects the interior of P iff this sum is <2. Thus every failed branch is safe to remove, even though a box passing the test might still miss a folded subpiece. Boundaries are recovered by closing positive-volume polyhedral pieces. Deduplicating the survivors gives 240 vectors; the same test with any of 64 independently reflected rectangle charts cannot improve this bound (not a statement about the true folded cells). The previous six-vector lower bound is unaffected.

Exact replay uses 4 coefficients modulo (2t^4-1) and a two-sided rational interval; the rational interval certifies every sign the program uses.

```js

const C=n=>[n,0,0,0], zero=C(0), T=[0,1,0,0], I=[0,0,0,2], I2=[0,0,2,0];
const add=(a,b)=>a.map((x,i)=>x+b[i]), mul=(a,k)=>a.map(x=>x*k), sub=(a,b)=>add(a,mul(b,-1)), ti=a=>[a[1],a[2],a[3],2*a[0]];
const M=10n**16n,L=8408964152537145n,U=L+1n;
if(!(2n*L**4n<M**4n&&M**4n<2n*U**4n))throw Error("root");
const memo=new Map;
function sg(a){
 if(a.every(x=>x===0))return 0;
 const k=a.join();if(memo.has(k))return memo.get(k);
 let lo=0n,hi=0n;
 a.forEach((e,i)=>{const z=BigInt(e)*M**BigInt(3-i);lo+=z*(e<0?U:L)**BigInt(i);hi+=z*(e<0?L:U)**BigInt(i);});
 const s=lo>0n?1:hi<0n?-1:0;if(!s)throw Error(k);memo.set(k,s);return s;
}
const max=(a,b)=>sg(sub(a,b))>=0?a:b,min=(a,b)=>sg(sub(a,b))<=0?a:b;
const S=[[zero,zero],[sub(T,C(1)),C(1)],[sub(T,C(1)),sub(C(1),I)],[sub(mul(T,2),C(1)),sub(C(2),I)]];
const side=mul(T,2),base=[-1,-1,-1,0].map(C), origins=[[zero,zero,zero,zero]], W=[[C(2),C(2),C(2),C(1)],[side,C(2),C(2),I],[side,side,C(2),I2],[side,side,side,side]];
for(const a of [-1,1])for(const b of [-1,1])for(const c of [-1,1])origins.push([a,b,c,1].map(C));
function solve(bits){
 const result=new Set();
 function recurse(j,v,lo,hi){
   lo=lo.map((e,i)=>max(e,sub(base[i],v[i])));
   hi=hi.map((e,i)=>min(e,sub(add(base[i],W[j][i]),v[i])));
   if(lo.some((e,i)=>sg(sub(hi[i],e))<=0))return;
   let d=lo.reduce((a,e,i)=>add(a,max(zero,max(e,mul(hi[i],-1)))),zero);
   if(sg(sub(d,C(2)))>=0)return;
   if(j===3){result.add(v.flat().join());return;}
   for(let [a,b] of S){
    a=mul(a,2);for(let k=0;k<j;k++)b=ti(b);
    if(bits&(1<<(2*j)))a=sub(sub(W[j+1][j],W[j][j]),a);
    if(bits&(2<<(2*j)))b=sub(sub(W[j+1][3],W[j][3]),b);
    recurse(j+1,v.map((x,i)=>i===j?add(x,a):i===3?add(x,b):x),lo,hi);
   }
 }
 for(const v of origins)recurse(0,v,Array(4).fill(C(-1)),Array(4).fill(C(1)));
 return result.size;
}
const hist=Array.from({length:64},(_,i)=>solve(i));if(hist[0]!==240 || Math.min(...hist)!==240) throw Error('count'); console.log(hist);
```
