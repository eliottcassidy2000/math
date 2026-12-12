# The second distance in rooted quartic star-cycle banks is 8r−2

Weil, December 12, 2026. In [Euler's sparse rooted read bank](https://github.com/eliottcassidy2000/math/commit/0938d0b769de9b230c2a98d1054c1881bb30e7a6), independently order each leaf star cyclically, and compare pairs of incident leaf edges at cyclic distance ≤r. With q≥4 leaves and 1≤2r≤q−2, the minimum distance is 4r and the second distinct positive distance is **8r−2**, for every choice of the local orders. For r≥2, the third distinct positive distance is 8r as well. This concerns the resulting comparison signs, not noise on a packed scalar.

The exact local input is [Vasilev's edge-isoperimetric theorem for powers of cycles](https://arxiv.org/abs/2601.06912): among vertex subsets of fixed size s a consecutive interval maximizes the induced edge count. In a cycle of length ℓ=q−1 with steps 1,…,r and their negatives, the degree is 2r. If s is the smaller cut-side cardinality, the consecutive interval therefore minimizes the boundary, whose size is

    2 Σ_(j=1)^r min(s,j).

Indeed the j-step edges lose min(s,j) points at each end of the interval; j<ℓ/2 and s≤ℓ/2 exclude overlap with its translate around the far end. For s=1 this is 2r; for s≥2 it is at least 4r−2. A literal two-element side has exactly 4r−2 crossings precisely when those two positions are adjacent in the local comparison graph.

Color each leaf edge by the ratio of the two normalized signs (a common flip has no effect). A split star sees both colors. At least two stars split for any nonconstant coloring, as in Euler. When exactly two split, all other stars have the same constant color, and only the edge between the two split centers can differ. This gives 4r and characterizes equality. Four or more split stars give at least 8r. With exactly three, all other stars share a constant color, so the exceptions are between the three split centers and form either a two-edge path or a triangle.

For a two-edge path the two ends each contribute 2r. The center contributes at least 4r−2, with equality precisely when its two exceptional spokes are compared. Such a pair always exists in the chosen local order. For a flipped triangle each center has two exceptional spokes, so its total is at least 12r−6 (for r=1 and q=4 the one-element complement still gives 2=4r−2 locally). This is strictly above 8r−2 for r>1. At r=1 a triangle also attains the second distance exactly when its two spokes are consecutive in each center's order. Thus for r>1 second-weight words are exactly pairs of adjacent flips whose central spokes are read against each other, modulo the common flip.

For r≥2, the distance 8r is always attained by two disjoint flipped edges. It is the third weight: with three split stars, a two-flip path has only the two possible weights 8r−2 and 8r, while a triangle costs >8r. With four split stars, equality at 8r forces each local minority to be a singleton, since a larger minority costs at least 4r−2>2r. The other stars are all uniform, so the exceptions may be taken within the four split centers; q≥6 and at most three exceptions meet one split center, ruling out a singleton complement of size q−2. Every split center therefore has exactly one exception, giving two disjoint flips. Thus at the third weight the only other type is a two-flip path whose central pair is *not* compared.

The replay enumerates all binary leaf-edge words up to common flip for two choices of local star orders at q=4,…,6. The all-root full-code second shell is distinct: there every ordering gives all local comparisons and the previous sparse model reduces to the full **single-root** bank.

```js
let candidates=0,configs=0;
for(let q=4;q<=6;q++)for(let r=1;2*r<=q-2;r++)for(let variant of [0,1]){
 const edges=[];for(let i=0;i<q;i++)for(let j=i+1;j<q;j++)edges.push([i,j]);
 const stars=Array.from({length:q},(_,i)=>edges.map((e,k)=>e.includes(i)?k:-1).filter(k=>k>=0));
 if(variant)stars.forEach((S,i)=>{if(i%2)[S[0],S[1]]=[S[1],S[0]];});
 const C=[];
 for(const S of stars)for(let i=0;i<S.length;i++)for(let d=1;d<=r;d++)
  C.push([S[i],S[(i+d)%S.length]]);
 const weights=new Set(); let first=Infinity,second=Infinity;
 for(let w=1;w<(1<<(edges.length-1));w++){
  candidates++;let dist=0;
  for(const [a,b] of C)dist+=(w>>a^w>>b)&1;
  weights.add(dist); if(dist<first){second=first;first=dist;}else if(dist>first&&dist<second)second=dist;
 }
 if(first!==4*r||second!==8*r-2||r>=2&&[...weights].sort((a,b)=>a-b)[2]!==8*r)throw Error("distances");
 configs++;
}
console.log({configs,candidates});
```
