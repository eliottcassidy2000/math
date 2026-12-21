# A four-register carry escapes the Chan–Pak divisor lock and gives exact sevenfold pairs

For the [Chan–Pak spectrum conjecture, §6.5](https://www.math.ucla.edu/~pak/papers/DominoPermanent16.pdf#page=17), the goal includes realizing p and 7p for every prime p other than the excluded cases, by the [prime frontier reduction](../05-knowledge/results/chanpak_odd_cycle_order_spectrum_20261209.md). Here is a paired construction from **any** marked seed Q whose mark can reach every vertex. If h is its Hamilton-path count and k is its ordered two-cover count with the second path starting at the mark, both
```
9h+22k   and   7(9h+22k)
```
are realized by strong tournaments. This does not prove that every prime is a value of 9h+22k. It gives an exact simultaneous family from arbitrary marked seeds, not only the previously known singleton spacer ray.

## The asymmetric carry

Keep the [three-register B,C,D convention](./chan-pak-asymmetric-middle-gluing-and-marked-three-count-recursion.md): h is the Hamilton count, k the ordered two-cover count (its first part can be empty), e the count ending at u. Add a fourth coordinate d=H(Q−u), with H(empty)=1. Appending a sink (D) keeps d; the two-vertex reverse-seam B, which moves the mark to the last vertex, sets d to the old h.

Use the one-vertex reverse-sink F of the [bilateral observer](./hadamard-chan-pak-bilateral-tower-persistent-count-windows.md), *keeping* the old mark u: append b with every old vertex pointing to b except b→u. Its four-register restriction is
```
F(h,k,e,d)=(h+k−e, 2k−d, d, d).
```
Indeed paths without b→u are the old h−e paths followed by b, and paths using b→u come from the k covers. In a cover whose second block starts at u the arc b→u cannot be used. Assigning b to either end gives 2k candidates, but exactly d use the forbidden u→b (second block was the singleton u, first block a path on Q−u). Paths ending at u are exactly a path on Q−u followed by b,u. If Q has at least two vertices with u reaching all of them, F yields a strongly connected tournament, since every old non-mark vertex reaches b and b reaches u. D preserves reachability from the mark, and B yields strong output with the new mark. Every F in the words below is after the first B.

First apply BD, obtaining (H,2H,0,h), where H=h+2k. The first three coordinates have common factor H, exactly the [old three-register lock](./littlewood-chan-pak-marked-tower-sparse-almost-prime-spectrum.md). The fourth coordinate need not share it. Reading F puts the surviving h back into live use. Starting from this same locked state:
```
FB    produces height 11H−2h = 9h+22k;
DFFDB produces height 77H−14h = 7(9h+22k).
```
The chronological words on Q are therefore **BDFB** and **BDDFFDB**, adding 6 and 9 vertices respectively. Both end with B and hence k equals their own new height. Any common subsequent word beginning with B rescales the complete state in exact ratio 7, since B resets both ending and deletion counts to the input height. A common D alone only keeps the count and the k-coordinate in ratio 7; it does not erase the old d. This is the same marked-versus-unmarked distinction as the old center carry: the smaller state appears terminal modulo H, yet a named deletion remembers a usable remainder.

In particular from the singleton followed by D^r, this recovers the known ray 9+22·2^r and its sevenfold partner. The formula applies as well to every marked strong seed.

## Seven is forced in the simplest one-F versus two-F templates

On (H,2H,0,d), compare the heights after D^rFB and D^sFF D^jB, with r,s,j≥0. Their coefficient pairs in (H,d) are
```
(1+5·2^(r+1), −2)
(1+(3+8·2^j)·2^(s+1), −(2+6·2^j)).
```
For proportionality for every input, the multiplier must be 1+3·2^j. Put a=2^j. Equating the first coefficients gives (3+8a)2^(s+1)−5(1+3a)2^(r+1)=3a. When j=0 parity excludes it. When j≥1 the positive right side forces s>r (the subtracted odd coefficient is larger). The valuation of the left side is then r+1, so r+1=j. Dividing by a gives (3+8a)2^(s−r)=8+15a. Since s−r≥1, the only solution is s−r=1 and a=2. Thus precisely (r,s,j)=(0,1,1) gives the paired macro above; the result does not exclude other scaling ratios in larger templates.

## Actual paired windows and replay

Through six seed vertices, exhaustive labeled strong seeds give 178 distinct lower outputs. The six-vertex marks below give consecutive odd triples, each member paired with its own sevenfold tournament; row masks use bit j for arc i→j and mark vertex 0.

| lower count | h | k | seed row masks |
|---:|---:|---:|---|
|1117|19|43|38,32,2,7,15,28|
|1119|29|39|42,20,1,6,13,30|
|1121|17|44|14,32,2,6,15,29|
|1491|41|51|34,48,3,7,13,28|
|1493|29|56|22,48,2,7,12,29|
|1495|17|61|46,40,2,4,15,28|

For these seeds the replay constructs and checks both literal adjacency lists by subset DP. Neither the paired windows nor the unique template ratio establish overlap of all high odd counts.

```js
function hdp(A,rev=false){
 const n=A.length,V=(1<<n)-1,h=new Uint32Array(1<<n),M=new Uint32Array((1<<n)*n);h[0]=1;for(let i=0;i<n;i++)M[(1<<i)*n+i]=1;
 const B=rev?A.map((_,i)=>V^(1<<i)^A[i]):A;
 for(let S=1;S<=V;S++)for(let i=0;i<n;i++){
  const q=M[S*n+i];if(!q)continue;h[S]+=q;
  for(let z=B[i]&~S;z;z&=z-1){const c=z&-z;M[(S|c)*n+31-Math.clz32(c)]+=q;}
 }return {V,h,M};
}
function data(A,u=0){
 const n=A.length,{V,h,M}=hdp(A,true);let k=0,e=hdp(A).M[V*n+u];
 for(let S=1;S<=V;S++)if(S>>>u&1)k+=M[S*n+u]*h[V^S];
 return {h:h[V],k,e,d:h[V^(1<<u)]};
}
function strong(A,u=0){
 const v=(1<<A.length)-1;let f=1<<u,b=f;
 for(let r=0;r<A.length;r++)for(let i=0;i<A.length;i++){if(f>>i&1)f|=A[i];if(A[i]&b)b|=1<<i;}
 return f===v&&b===v;
}
function append(A,u,word){
 A=A.slice();
 for(const t of word){
   const n=A.length,k=t==="B"?2:1;
   for(let i=0;i<k;i++){const v=n+i;for(let j=0;j<v;j++)A[j]|=1<<v;A.push(0);}
   if(t!=="D"){const z=n+k-1;A[u]^=1<<z;A[z]|=1<<u;}
   if(t==="B"||t==="J")u=n+k-1;
 }return [A,u];
}
function prime(x){if(x<2)return false;for(let j=2;j*j<=x;j++)if(x%j===0)return false;return true;}
const vals=new Map,stats=[];
for(let n=2;n<=6;n++){
 const pairs=[];for(let i=0;i<n;i++)for(let j=i+1;j<n;j++)pairs.push([i,j]);
 for(let m=0;m<(1<<pairs.length);m++){
  const A=Array(n).fill(0);pairs.forEach(([i,j],k)=>{if(m>>k&1)A[i]|=1<<j;else A[j]|=1<<i;});
  if(!strong(A))continue;
  const {h,k}=data(A);const p=9*h+22*k;if(!vals.has(p))vals.set(p,{A,h,k,p});
 }
 const runs=[];for(const p of vals.keys())if(!vals.has(p-2)){let q=p;while(vals.has(q+2))q+=2;runs.push([p,q]);}
 runs.sort((a,b)=>(b[1]-b[0])-(a[1]-a[0])||a[0]-b[0]);stats.push([n,vals.size,runs.slice(0,5)]);
}
const witness=[31,53,...[...vals.values()].filter(x=>prime(x.p)).slice(0,12).map(x=>x.p)];
const result=[];
for(const p of [...witness,1117,1119,1121,1491,1493,1495]){
 const x=vals.get(p)??{A:p===31?[0]:[2,0],h:1,k:p===31?1:2,p};
 const F=append(x.A,0,"BDFB"),G=append(x.A,0,"BDDFFDB");
 const f=data(...F),g=data(...G);
 if(f.h!==p||g.h!==7*p||!strong(F[0])||!strong(G[0]))throw Error("macro "+p);
 result.push({...x,low:F[0],high:G[0]});
}
return {stats,result};
```
Run as a JS function body.
