# Tournament switching cannot recover a Frobenius coset action beyond rank two

[Gauss's coset action](https://github.com/eliottcassidy2000/math/blob/e2acdaabb3a97f6978df45e62bafdb61434122fb/research/gauss-frobenius-tower-coset-action-block-chain.md) on a tower of depth n contains the regular translation group V=F₂^n. Those translations obstruct a plain invariant tournament. A stronger obstruction survives allowing **arbitrary vertex switching and even global converse**: for n≥3 no switching class up to converse can retain all translations. More generally a subgroup of the regular translations retained this way has rank at most two, regardless of the total number of addresses.

Here switching means negating every arc sign across a vertex cut, i.e. conjugating the off-diagonal skew sign matrix A by a diagonal matrix of signs. Global converse negates A. The statement concerns these specified arcs on the bare addresses, not a colored orbital graph or a higher-dimensional geometric lift.

## Proof by the square map of the switching lifts

There are at least three vertices in the nontrivial argument. No diagonal sign change sends A to −A: on a triple, multiplying its three required edge sign changes would give −1 rather than +1. So for a translation t that preserves the switching class up to converse, its converse sign χ(t) is unique. Composition shows χ is a character V→{±1} (or on the retained translation subgroup). Choose a signed permutation M_t lifting t with M_t^T A M_t=χ(t)A. Two lifts differ by a diagonal automorphism of A, which is ±I because every off-diagonal entry is nonzero. The lifts therefore form a central extension with kernel ±I.

For t≠0, the underlying translation exchanges every address x with x+t. If its two signed permutation coefficients on that pair are ε_x and ε_(x+t), skewness forces ε_x ε_(x+t)=−χ(t) by evaluating the matrix identity on that pair. Thus M_t²=−χ(t)I. For t=0 a lift squares to I.

Write M_t²=(-1)^(q(t))I and χ(t)=(-1)^(ell(t)), with ell linear. The square map in a central extension of an elementary abelian group is quadratic: its polarization is the commutator bit and is bilinear by centrality of commutators. Therefore q+ell is quadratic as well. But it is exactly the indicator of nonzero vectors. For independent a,b,c its polarization has value 1 on (a,b), (a,c) and (a,b+c), contradicting bilinearity. It follows that the retained translation rank is at most two. The obstruction is intrinsic to switching, not a count of the undirected pair colors.

## Sharpness and the two-rung boundary

For n=2 the full affine address group from the tower is translations together with J:(x,y)→(x+y,y). The rank-two bound is attained for the translations even without converse: normalize the root to beat the other three vertices, and orient those three as a directed cycle. Both cycle directions work. The unipotent J swaps two nonzero addresses and fixes the root. If it were a switching automorphism, in the root-normalized tournament its switching signs would have to be constant, so it would be a genuine transposition automorphism of the other three vertices, impossible. It *is* a switching anti-automorphism of the cyclic examples: switch the three nonroot vertices after reversing. Thus the full n=2 tower action can be retained only when global converse is allowed. The eight normalized shapes give two translation-only classes without converse, and four classes up to the permitted switching/converse actions that retain the full affine group, as explicitly counted below; the number four refers to oriented switching classes, before identifying a class with its converse.

The central extension over the ordinary translation action of a cyclic example is quaternion: all six lifts of the three nonidentity translations square to −I. Compare the [mixed and scalar checkerboard 2-core square maps](https://github.com/eliottcassidy2000/math/blob/6cfbeb3397719cf05dbd356294af8201d510bdec/research/hardy-checkerboard-36864-rungs-square-maps-and-order-census.md): here an attempted tournament read forces a particular quadratic square law, rather than recovering the whole core or all the orbital colors.

```js
const census=function census(n){
const N=1<<n, es=[];for(let i=1;i<N;i++)for(let j=i+1;j<N;j++)es.push([i,j]);
const ans=[];
for(let w=0;w<(1<<es.length);w++){
 const A=Array.from({length:N},()=>Array(N).fill(0));
 for(let j=1;j<N;j++)A[0][j]=1,A[j][0]=-1;
 for(let k=0;k<es.length;k++){const [i,j]=es[k];A[i][j]=w>>k&1?1:-1;A[j][i]=-A[i][j];}
 function signs(p){const s=[1,-1].filter(b=>{const d=A[0].map((_,j)=>j?b*A[p[0]][p[j]]:1);for(let i=0;i<N;i++)for(let j=i+1;j<N;j++)if(d[i]*d[j]*A[p[i]][p[j]]!==b*A[i][j])return false;return true;});return s;}
 const ts=A.map((_,i)=>signs(A.map((_,j)=>i^j)));
 const J=signs(A.map((_,i)=>i^((i>>1)&1)));
 ans.push([w,ts,J]);
}
return [ans.filter(([w,t,j])=>t.every(x=>x.includes(1))&&j.includes(1)).map(x=>x[0]),ans.filter(([w,t,j])=>t.every(x=>x.includes(1))).map(x=>[x[0],x[2]]),ans.filter(([w,t,j])=>t.every(x=>x.length)&&j.length).map(x=>[x[0],x[1],x[2]])]
};
const [pure,trans,signed]=census(2);
if(pure.length||String(trans.map(x=>x[0]))!=='2,5'||String(signed.map(x=>x[0]))!=='1,2,5,6')
 throw Error('four-address census');
```
