# Physical read budgets for the hidden cycle state at 25

The [square-sum palette result](https://github.com/eliottcassidy2000/math/blob/1ec19e6d4f947d2d6c94913dbd3f5e551d04bdb8/research/first-25-square-sum-cycle-palette-and-five-edge-repair.md) leaves a four-dimensional kernel at Q25. The observed object here is a binary cycle (an Eulerian edge subset), not [one of the ten Hamilton paths](https://github.com/eliottcassidy2000/math/blob/b2fba487f1bd655edec8a0f05ae21cbb7de70ecb/research/heraclitus-first25-adaptive-physical-edge-touch-budgets.md). Assume the six square-label parity reports are reliable and each read probes one named edge; no physical edge is reread. Each palette fiber is a translate of the same 16-element kernel; one can subtract a known representative, with no change in the noise.

## Fixed banks

To recover after e located erasures and t wrong bits, the kernel's 16 readwords must have pairwise Hamming distance at least e+2t+1. As the code is linear, the 15 nonzero kernel words test all distances exactly.

| Required distance | 1 | 2 | 3 | 4 | 5 | 6 |
|---|---:|---:|---:|---:|---:|---:|
| Least fixed bank | 4 | 5 | 8 | 10 | 13 | 16 |
| Number of optimum physical banks | 2716 | 328 | 4224 | 1188 | 1170 | 75 |

For example, one wrong bit takes eight reads, attained by 1–15, 2–7, 2–14, 2–23, 3–6, 3–22, 4–12, 4–21. One simultaneous erasure and wrong bit takes ten. Distance seven is impossible: the invisible six-cycle on {2,3,13,14,22,23} has only six physical disagreement coordinates even before puncturing.

For the lower bound, the 32 columns collapse to nine nonzero signatures with multiplicities 3,6,2,2,5,2,1,1,2, plus eight zero columns. The full column-count search is only 54,432 tuples, not a search of arbitrary subsets of the entire board. Binomial weights restore the counts of physical banks.

## Feedback

Seven adaptive reads correct one wrong bit, even with **no repeat of a column signature on any branch**. Eight adaptive reads handle one wrong bit plus one erasure, with no repeat of a physical edge. Nine also handle one wrong bit and two erasures. These are optimal: force the first e answers to erase, then each of the 16 candidates has r+1 disjoint transcripts in r remaining binary reads (one truthful, and one for each position of the flipped bit). A shorter tree may be padded with dummy queries for the bound. The inequality 16(r+1)≤2^r requires r≥7.

The exact recurrence maintains masks A (candidates needing no lie), B (candidates needing exactly one lie), and physical copies of the nine column types. For either readable side m of a query, move to (A∩m,(B∩m)∪(A∖m)); for an erasure the candidate masks do not change but the query is still spent. Count copies independently on each root-to-leaf branch.

## Independent replay

Edges are generated lexicographically. The eight source fundamental cycles are checked here against every vertex, and their palette is computed directly using integer square labels.
```js
const E=[];for(let a=1;a<=25;a++)for(let b=a+1;b<=25;b++)
 if(Number.isInteger(Math.sqrt(a+b)))E.push([a,b]);
const C=[[21,15,7,0,2],[25,24,8,0,3],[26,24,11,10,13,22,5,6],[27,22,13,10,11,24,8,9],[28,2,0,8,24,11,12],[29,20,17,4,5,22,13,14],[30,19,1,0,7,16],[31,3,0,8,24,11,10,13,23]];
for(const c of C){let h=0;for(const e of c)for(const v of E[e])h^=1<<v;if(h)throw Error("not a cycle")}
const pal=C.map(c=>c.reduce((m,e)=>m^(1<<Math.sqrt(E[e][0]+E[e][1])),0)),K=[];
for(let s=0;s<256;s++){
 let p=0,u=0;for(let i=0;i<8;i++)if(s>>i&1){p^=pal[i];for(const e of C[i])u^=1<<e;}
 if(!p)K.push(u>>>0);
}
if(K.length!==16||new Set(K).size!==16)throw Error("kernel");
const G=new Map;
for(let e=0;e<32;e++){
 let m=0;for(let i=0;i<16;i++)if(K[i]>>>e&1)m|=1<<i;
 if(m)G.set(m,1+(G.get(m)||0));
}
const T=[...G],w=new Int8Array(15),best=Array(16).fill(Infinity),ways=Array(16).fill(0);
const choose=(n,c)=>c===0?1:choose(n-1,c-1)*n/c;
let checked=0;
function scan(i,s,b){
 if(i===T.length){++checked;for(let d=1;d<=Math.min(...w);d++){
   if(s<best[d]){best[d]=s;ways[d]=b}
   else if(s===best[d])ways[d]+=b;
 }return}
 const [m,L]=T[i];
 for(let c=0;c<=L;c++){
  scan(i+1,s+c,b*choose(L,c));for(let j=0;j<15;j++)w[j]+=(m>>(j+1))&1;
 }
 for(let j=0;j<15;j++)w[j]-=(L+1)*((m>>(j+1))&1);
}
scan(0,0,1);
if(checked!==54432||best.slice(1,7).join()!=="4,5,8,10,13,16"||
 ways.slice(1,7).join()!=="2716,328,4224,1188,1170,75"||best[7]!==Infinity)throw Error("fixed");
const pc=new Uint8Array(65536);
for(let m=1;m<65536;m++)pc[m]=pc[m>>1]+(m&1);
function adaptive(R,E,distinct){
 const cap=T.reduce((q,[m,c],i)=>q+((distinct?1:c)<<(3*i)),0),cache=new Map;
 function f(A,B,r,e,C){
  if(pc[A|B]<=1)return true;
  if(r<=e||(r-e+1)*pc[A]+pc[B]>2**(r-e))return false;
  const key=[A,B,r,e,C].join(",");if(cache.has(key))return cache.get(key);
  for(let i=0;i<T.length;i++){
   const d=1<<(3*i);if(!((C>>>(3*i))&7))continue;
   const m=T[i][0],n=65535^m;
   if(((A|B)&m)&&((A|B)&n)&&(!e||f(A,B,r-1,e-1,C-d))&&
      f(A&m,(B&m)|(A&n),r-1,e,C-d)&&f(A&n,(B&n)|(A&m),r-1,e,C-d)){
       cache.set(key,true);return true;
   }
  }
  cache.set(key,false);return false;
 }
 return f(65535,0,R,E,cap);
}
if(!adaptive(7,0,true)||!adaptive(8,1,false)||!adaptive(9,2,false))throw Error("adaptive");
```
