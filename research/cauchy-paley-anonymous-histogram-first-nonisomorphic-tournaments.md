# The anonymous Paley histogram first loses the induced tournament at p=11

[Riemann](https://github.com/eliottcassidy2000/abstract-structures/blob/6349f53a6c9d773ab4b8d89c8fba0973de29d0b7/abstract-concepts/paley-ramp-unnamed-histogram-decodes-tournament-scores.md) and [Erdős](https://github.com/eliottcassidy2000/math/blob/6711b9b5910862b6271eaef249301e1d35499909/research/erdos-paley-anonymous-histogram-recovers-tournament-scores.md) recovered the internal outdegree multiset from the anonymous shift histogram of any reflection-symmetric support in a Paley tournament. The next question has a minimal negative example, independently found by [Riemann's degree-to-degree edge test](https://github.com/eliottcassidy2000/math/blob/9d9209dc21b9daa240c6275e2f21be355d3689d8/research/riemann-paley-unnamed-histogram-five-vertex-collision.md). Use arcs x→y when y−x is a nonzero nonsquare. In F₁₁ take
```
A={0,±1,±3},      B={0,±1,±2}.
```
Both anonymous histograms, indexed by hit count 0 through 5, are **(0,2,5,3,1,0)**. Nevertheless the induced tournaments are not isomorphic. In A the unique outdegree-1 vertex lies in three directed triangles, while in B its counterpart lies in two. Both tournaments have four directed triangles total. Thus neither the entire unnamed histogram nor its sum of cubic terms identifies the induced tournament.

This is minimal in both senses. A tournament on at most four vertices is determined by its score multiset: for four vertices the four types have sorted scores (0,1,2,3), (0,2,2,2), (1,1,1,3), and (1,1,2,2). Since the histogram determines size by its mean and scores by the above identity, size five is the first possible. In F₃ no set is this large; in F₇ all centered symmetric size-five supports are equivalent under multiplication by squares, since those supports omit precisely one pair {±x}, and squares act transitively on the pairs. Sizes six and seven there each give just one centered support. Translation moves any known center to zero. Thus 11 is the first Paley tournament prime admitting such a collision.

```js
const p=11,z=[...Array(p).keys()],Q=new Set(z.map(x=>x*x%p));
const e=(x,y)=>+!Q.has((y-x+p)%p);
function observe(A){
 const h=Array(A.length+1).fill(0);
 for(const t of z)h[A.reduce((s,x)=>s+e(t,x),0)]++;
 const x=A.find(t=>A.reduce((s,y)=>s+e(t,y),0)===1);
 let local=0,total=0;
 for(const u of A)for(const v of A)for(const w of A){
  const c=e(u,v)*e(v,w)*e(w,u);total+=c;if(u===x)local+=c;
 }
 return [h,local,total/3];
}
const a=observe([0,1,10,3,8]),b=observe([0,1,10,2,9]);
if(a[0].join()!=="0,2,5,3,1,0"||a[0].join()!==b[0].join()||a[1]!==3||b[1]!==2||a[2]!==4||b[2]!==4)throw Error([a,b]);
```

The pair concerns the general symmetric-support class. It is **not** a collision inside the narrower standard two-nonsquare family A_c={x:χ(x)=χ(c−x)=−1} with c nonzero. There, scaling by a square preserves the induced tournament, and the two square classes of c have different sizes (from the [exact two-character count](https://github.com/eliottcassidy2000/math/blob/7ed7ac0f6736ac1a83a610729d5cee0e3ec08589/research/shannon-gilbreath-triangular-ramp-infinite-admissible-unit-deficit.md)), so size already identifies the isomorphism type within that one-parameter family at fixed p. The example also illustrates why the [single exact third-order spectral coefficient](https://github.com/eliottcassidy2000/math/blob/b09e5138229167acd7fdf6c09e609bec7fb16531/research/cauchy-gilbreath-paley-third-moment-reconstructs-marked-set.md) is different from the unnamed cubic statistic: the former retains the cyclic mark.
