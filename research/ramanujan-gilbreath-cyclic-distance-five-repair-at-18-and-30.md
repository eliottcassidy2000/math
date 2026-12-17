# Optimal three-local distance five at clocks 18 and 30

The [tail-biting length table](https://github.com/eliottcassidy2000/math/blob/cd5a600fbd849371738c3bc12e77cbc5af6d2dea/research/weil-gilbreath-three-local-tail-biting-distance-all-clock-lengths.md) leaves an initial exception at 18 and a wrap exception at 30. Both are exceptions to the stencil, **not** to the attainable budget. Keep the full (1,3) cycle. Change only the second cycle, used at the two phases i not congruent to zero modulo three:

| Flags | Second stencil | Total distinct queries |
|---:|:---:|---:|
| 18 | (4,11) | 30 |
| 30 | (1,8) | 50 |

Every check touches three flags. In each second stencil the offsets 0,a,b represent the three different residue classes modulo three, so every flag occurs in exactly two of the retained second-cycle checks. It also occurs in three first-cycle checks. Hence every singleton gives weight five, and counting those incidences gives the matching lower bound on the number of queries. The query shapes are in different translation classes; within each family the orbit is free (a three-element set with a period would be an equilateral triple). Thus no check repeats. With the previous table this closes every multiple of three at least 18.

## A small inverse witness instead of enumerating all 2^30 inputs

Use bit i for position i and let T be cyclic forward shift. Write A=1+T+T³ and B=P(1+T^a+T^b), where P deletes phase zero. The words 189899 and 388914361, respectively, satisfy A z=1 (a single pulse). The shifts of z give an explicit inverse to A, since A commutes with shifts. An input can fail the distance-five test only if its full-cycle syndrome is a nonzero word with at most four ones. Enumerate just these syndromes, recover the input by XORing shifted copies of z, and check the weight of B. This is the same marked-coordinate principle as the [syndrome atlas](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/named-read-fanin-syndrome-layers.md), now in physical cyclic coordinates. The more distant [named seam atlas](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/absolute-difference-seam-direction-versus-binary-erasure.md) explains why collapsing the phase mark would discard the test. This is a finite readout result, not a new prime prefix or an arithmetic ascent bound.

```js
function prove(m,a,b,inv){
 const mask=(1<<m)-1;
 const sh=(x,j)=>((x<<j)|(x>>>(m-j)))&mask;
 const wt=x=>{let w=0;for(;x;x&=x-1)w++;return w;};
 let keep=0;
 for(let i=0;i<m;i++)if(i%3!==0)keep|=1<<i;
 if((inv^sh(inv,1)^sh(inv,3))!==1)throw Error("inverse");
 const X=Array.from({length:m},(_,i)=>sh(inv,i));
 let ct=0;
 function walk(i,k,x){
  if(k){
   ct++;
   if(k+wt(keep&(x^sh(x,a)^sh(x,b)))<5)throw Error([m,i,k,x]);
  }
  if(k===4)return;
  for(let j=i;j<m;j++)walk(j+1,k+1,x^X[j]);
 }
 walk(0,0,0);
 return ct;
}
if(prove(18,4,11,189899)!==4047 || prove(30,1,8,388914361)!==31930)
 throw Error("syndrome census");
```
