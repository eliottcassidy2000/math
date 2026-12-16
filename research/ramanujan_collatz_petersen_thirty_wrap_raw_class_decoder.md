# Raw-parity Petersen class test in the 30-wrap square on both Collatz rails

The [third-strip obstruction](https://github.com/eliottcassidy2000/math/blob/a9ba8957ee08017ea4ec5b79aad9880b48dec6c1/research/collatz-petersen-third-strip-exclusion-through-32.md) excludes a bank realizing all 15 exact Petersen edge supports, even with real products. It does not exclude the same *task*: determine which pentagon contains a single hidden vertex, without recovering the vertex. Here are two literal square-crop witnesses (one on either distance-12 rail). Each uses eight fixed cells, or at most six of those cells under feedback, with one arbitrary wrong reply. Five queries do not suffice **in these eight-cell menus**. No optimality over all literal menus is asserted.

The hidden table is either (m_i) or (m_i+12) at one of the ten scales (i); the decoder is given neither. The output class depends only on (i). In rooted Petersen coordinates it is {0,1,3,4,9} versus {2,5,6,7,8}; the two induced graphs are pentagons. Reading cell (x,y) returns the parity of the least nonnegative residue xy modulo the hidden table order. No subtraction by the unknown-scale baseline, independent access to a second table, or computation of an XOR between two physical reads is assumed. The eight products are distinct. Their two coordinates lie in the displayed physical square, and every product is <31M where M is the minimum order.

This answers the baseline issue in the [abstract one-triple class test](https://github.com/eliottcassidy2000/math/blob/d28141576bbc043b776bb690edb1e87608a12d73/research/weil-petersen-one-triple-class-read-six-seven-eight.md) in a different way: use whatever raw parity the cell provides, rather than requiring each cell to retain a prescribed support. In the first rail, the first of our eight cells does not even flip on any scale, yet it distinguishes scale classes in combination with the other cells. The paired difference mask alone would discard that information. It is also why this construction cannot be used to infer an eight-read test for whether the hidden order is the lower or the higher member of its pair. This does not prove any Collatz convergence or an asymptotic square-crop lift; it exhibits two exact common-order certificates.

## Replay

The 20 words are indexed by 2i for the lower table and 2i+1 for the upper. Check minimum cross-class word distance three and then solve the finite feedback recurrence. Exactly one of the two zero/one-error flags is present for a given word along a fixed transcript. Both rails can use the same class partition and the same algorithm but their coordinates differ.

```js
const data = [
 {
  "r": 297,
  "M": 373421865,
  "R": 107592,
  "orders": [
   373421865,
   712896297,
   882633513,
   458290473,
   388852521,
   481436457,
   666604329,
   1036940073,
   543159081,
   1222107945
  ],
  "cells": [
   [
    9638,
    107589
   ],
   [
    106465,
    107137
   ],
   [
    13252,
    107591
   ],
   [
    25718,
    106919
   ],
   [
    7404,
    90033
   ],
   [
    99061,
    106920
   ],
   [
    97181,
    107592
   ],
   [
    79512,
    107591
   ]
  ]
 },
 {
  "r": 1227,
  "M": 371860683,
  "R": 107367,
  "orders": [
   371860683,
   709915851,
   878943435,
   456374475,
   387226827,
   479423691,
   663817419,
   1032604875,
   540888267,
   1216998603
  ],
  "cells": [
   [
    32674,
    106661
   ],
   [
    7589,
    87471
   ],
   [
    100985,
    107366
   ],
   [
    8187,
    107359
   ],
   [
    6613,
    107352
   ],
   [
    40405,
    105420
   ],
   [
    55258,
    107367
   ],
   [
    5038,
    107362
   ]
  ]
 }
];
const all=(1<<20)-1,H=787407;
const pop=n=>n.toString(2).replaceAll("0","").length;
const E=Array.from({length:15},(_,i)=>i<3?[0,i+1]:
  i<9?[1+(i-3)%3,4+i-3]:[4+i-9,4+(i-8)%6]);
for(let i=0;i<10;i++)if(E.filter(([u,v])=>
  (u===i||v===i)&&((539>>u)^(539>>v))%2===0).length!==2)throw Error("not two rims");
for(const {r,M,R,orders,cells} of data){
  const products=cells.map(([x,y])=>{
    if(x<1||y<1||x>R||y>R||x*y>=31*M)throw Error("crop");
    return x*y;
  });
  if(Math.min(...orders)!==M||orders.some(m=>m%1536!==r)||
     new Set(orders).size!==10||new Set(products).size!==8)throw Error("layout");
  const moduli=orders.flatMap(m=>[m,m+12]);
  const Q=products.map(P=>moduli.reduce((s,m,i)=>s|((P%m&1)<<i),0));
  const word=moduli.map((_,i)=>Q.reduce((s,m,j)=>s|((m>>i&1)<<j),0));
  let d=8;
  for(let i=0;i<20;i++)for(let j=0;j<20;j++)
    if(((H>>i)^(H>>j))&1)d=Math.min(d,pop(word[i]^word[j]));
  if(d!==3)throw Error("fixed distance");
  function win(u,a,b,k){
    const live=a|b;
    if(!(live&H)||!(live&(all^H)))return true;
    if(!k)return false;
    for(let i=0;i<Q.length;i++)if(!(u>>i&1)){
      const x=Q[i],y=x^all,t=u|1<<i;
      if(win(t,a&y,(b&y)|(a&x),k-1)&&win(t,a&x,(b&x)|(a&y),k-1))return true;
    }
    return false;
  }
  if(win(0,all,0,5)||!win(0,all,0,6))throw Error("feedback optimum");
  console.log({r,M,R,d,fixed:8,adaptive:6});
}
```
