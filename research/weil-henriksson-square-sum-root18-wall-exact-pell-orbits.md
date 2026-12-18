# Exactly when the named 3–4–5 repairs hit the root-18 Pell wall

In the [prime-power and mixed-scale classification](https://github.com/eliottcassidy2000/math/blob/e86172b582be94705efa162ef26165b6c98fbc47/research/henriksson-square-sum-345-prime-power-and-mixed-scale-law.md), a route landing on the node 18 cannot go below w=18g²+12g+1. Here is the **complete orbit law for equality at that wall** for its four other endpoint labels. Equality is for a named route, not a claim that it beats any available bridge using node 16.

The root on the 18 side is 6g+1. For the other label x in {4,5,11,12}, put D=18+x and X=Dg+6. The other square root u gives the exact equivalence

    u²=Dg²+12g+1  iff  X²−D u²=36−D and X≡6 mod D,

with X>6 and u>0. For any of the units U+V√D below, multiplication acts by (X,u)→(UX+DV u,VX+Uu). The norm stays fixed. The residues X mod D are multiplied by U, not optimized independently. With L=36−D and α=X+u√D, reduce each positive solution into √L<=α<(U+V√D)√L. In this strip u>=0 and L<=X²<LU². The possible reduced X residues are the orbit of 6 under multiplication by U; each listed U has order at most two on that residue. Testing this bounded strip is complete even without requiring U to be fundamental. The original positive X must occur by a nonnegative sequence of multiplications from one reduced seed.

| Other label x | Unit (U,V) | Reduced (X,u) seeds | First positive g from each seed | Multiplication steps between later hits |
|---:|:---|:---|:---|---:|
| 4 | (197,42) | (6,1), (258,55) | 37716, 4620 | 2 |
| 5 | (24,5) | (6,1), (29,6) | 11, 1 | 1 |
| 11 | (9801,1820) | (6,1), (6026,1119) | 75424440, 4073160 | 2 |
| 12 | (11,2) | (6,1) | 4 | 1 |

In particular the marked node 11 has wall contacts, but its **first** is at g=4,073,160, with u=21,934,639. This is different from powers of the prime 11, which govern the earlier prime-power barrier. The count of hits for any one route up to G is `s_x log G/[h_x log(U+V√D)] + O(1)`, where s_x is the number of reduced seeds and h_x is the last column: X grows geometrically and the residue applies every h_x steps. Neither this logarithmic shelf count nor the incommensurate 2–3 mixed-scale mechanism determines which route first wins at a given large g.

Three archive bridges do actual work here: the [odd-square node-to-edge mirror](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/odd-square-mirror-node-address-and-edge-cutoff.md) keeps the two endpoint labels; the [repunit CRT column card](https://github.com/eliottcassidy2000/abstract-structures/blob/main/concepts/repunit-crt-columns/archive-notes.md) distinguishes the Pell unit from its residue action; the [support exchange card](https://github.com/eliottcassidy2000/abstract-structures/blob/main/concepts/inverse-totient-support-exchange/archive-notes.md) separates the marked label 11 from the prime support of a scale. This is square-sum routing, not a theorem about analytic zeros.

Exact finite replay (squares and products in the strip fit within exact integers):
```js
for(const [D,U,V,expected,scales] of [
 [22,197,42,[[6,1],[258,55]],[37716,4620]],
 [23,24,5,[[6,1],[29,6]],[11,1]],
 [29,9801,1820,[[6,1],[6026,1119]],[75424440,4073160]],
 [30,11,2,[[6,1]],[4]]
]){
 if(U*U-D*V*V!==1||((U*U-1)*6)%D)throw Error("unit");
 const L=36-D,S=[],hit=[];
 for(let X=1;X*X<L*U*U;X++)if(X*X>=L&&(X%D===6%D||X%D===(6*U)%D)){
  const z=(X*X-L)/D,u=Math.floor(Math.sqrt(z));
  if(u*u!==z)continue;
  S.push([X,u]);let y=X,b=u;
  while(y<=6||(y-6)%D)[y,b]=[U*y+D*V*b,V*y+U*b];
  hit.push((y-6)/D);
 }
 if(String(S)!==String(expected)||String(hit)!==String(scales))throw Error(D);
}
```
