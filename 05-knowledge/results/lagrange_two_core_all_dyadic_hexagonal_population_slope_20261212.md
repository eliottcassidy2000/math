# The two-core monomial population slope is a hexagonal area at every dyadic depth

In the [cutoff-eight population model](https://github.com/eliottcassidy2000/math/commit/923c3a60dab3307a7a819578f0078d54d84656c3), the two core variables gave ten literal half-height addresses but twelve effective monomial packing slots. This extends uniformly in the core depth.

Let the two core cutoffs be P=4ℓ, a power of two, the long cutoff D≥P another power of two, and r the number of square-zero marks. Then the optimal monomial cutoff is

    D[3ℓ² r + O_P(√r+1)].

The lower bound is D times the maximum of 3ℓ²r and the literal dimension bound M_r=P(P+1)/2+ℓ(2ℓ+1)r. For P=4,8,16,32,64 the exact unrestricted nonlinear cutoff is DM_r. Thus at the verified core depths the ratio of population slopes is 3ℓ/(2ℓ+1), up to 16/11 at cutoff 64. The monomial theorem is all-depth; the sharp nonlinear statement at larger depths remains open here.

## An exact triangular shadow

Write Δ_j for the nonnegative integer pairs of coordinate sum at most j. In the short address layer of any square-zero mark the core addresses are Δ_(2ℓ−1). Set

    S = Δ_ℓ − Δ_(ℓ−1).

The positive quadrant contributes C(ℓ+2,2) points to S, the negative contributes C(ℓ+1,2), and the origin is counted twice. Each strict mixed-sign quadrant contributes ℓ(ℓ−1) points. The total is 3ℓ². Moreover

    S−S ⊂ Δ_(2ℓ−1) − Δ_(2ℓ−1),

by regrouping the Minkowski sums; in fact equality holds, but inclusion suffices. Thus under any injective monomial projection of the small triangle the shadow is injective, and disjoint translates of the triangle give equally disjoint shadow translates. Their span fits the same interval after aligning minima, since every difference of shadow values is also a difference of triangle values. In a target of length N the boundary weights force this interval into the final floor(N/D) coefficients. Hence N≥3ℓ²rD, regardless of the tag sizes, signs, or rounding slack.

## A matching lattice at every ℓ

The lattice {(ℓa,ℓb): a≡b mod 3} has index 3ℓ². Its shortest nonzero vector in max(|x|,|y|,|x+y|) has length 2ℓ. Therefore placing small triangles at its sites never creates a collision. Inside an L×L square with L a multiple of 3ℓ, there are exactly L²/(3ℓ²) centers. Take L=3ℓ ceil(√(r/3)), and encode (x,y) by x+(L+2ℓ)y. The triangles fit the encoded rectangle injectively. Place their centers above the degree-(P−1) core triangle, using an offset (P−1)(L+2ℓ)+1. The whole top-address set fits in one block of length L²+O_P(L)=3ℓ²r+O_P(√r+1). As in the cutoff-eight proof, block length v gives a monomial read at target Dv.

## Exact nonlinear certificates through 64

For each P in 8,16,32,64 the code gives one polynomial f such that u and f have independent products of total degree ≤P−1 in the first P(P+1)/2 coefficients, and independent products of degree ≤P/2−1 in the first ℓ(2ℓ+1) coefficients. Multiplying the added square-zero jets by consecutive disjoint starting powers of u in the short boundary ring then fills blocks of precisely the smaller length. Triangular elimination followed by the [weighted long-mark lift](https://github.com/eliottcassidy2000/math/commit/6e027dc5c9d4b7f92909876043be158dae525442) attains DM_r. At P=4 the explicit pair u and u²+u³+u⁴+u⁹ in the linked lift gives the degree-three basis modulo u¹⁰; its first-degree products also span modulo u³. Thus P=4 has the same sharp nonlinear formula. The replay checks 629,136 shadow differences as well as the packed supports and the larger jet ranks.

```js
function rankJet(n,f){
 const m=(n+1)*(n+2)/2,mask=(1n<<BigInt(m))-1n;
 const mul=(a,b)=>{let z=0n;for(let j=b;j;j&=j-1n)z^=a<<BigInt((j&-j).toString(2).length-1);return z&mask;};
 const W=Array(m).fill(0n);
 let p=1n,r=0,c=0;
 for(let j=0;j<=n;j++,p=mul(p,f))for(let i=0;i+j<=n;i++){
  let z=(p<<BigInt(i))&mask;
  for(;z;){const h=(z&-z).toString(2).length-1;if(W[h])z^=W[h];else{W[h]=z;r++;break;}}
 }
 return r;
}
const tri=k=>Array.from({length:k+1},(_,i)=>Array.from({length:k-i+1},(_,j)=>[i,j])).flat();
const key=(x,y)=>x+256*y;
let checks=0;
for(const [P,f] of [[8,0xca89c2896n],[16,0xbaf6a3fc07c8c969487404d44d3fe7e726n],[32,0xf544f1cf2d3991af74c237bd992fe285191004dfd9357d226daee34846cb406a521ce460df71d210d9da8270a4a7033e2c680ef1fbed6a06654600d20ec3612e73f4n],[64,0x595202a85664037b5b86238df7ce4fd73093e9670b6c9533a5384c4613e9ab97012b84289548aafdeb0f090b4b0aeb5623ab92e98ee604b71fff19c0b589cf1c7d9ad5abeaf6627420d13e813be216d180340c6dfdaf843634e23748aa7382925b25f7218a8b29f2a2e2c40b2941d25b235355e8960713ba1997a4cad7b4c611ad92e8a1bb650170ac99998f4c581dd4dd6f6f61c66ab33b25156246b89b999727e7aa2c5121e8fa668bbf0c7092f95f0a2e58e1259862b1a7916fc496b5fd1c346a3ba8239fe0783e8f3480aba064d4287612696a8e223bc281cd44c1d1f09d0ca09d2386fce7fb3fb9fa09156e6051726c9be56489f1b8409c7ac7c7fd741bd150cean]]){
 const l=P/4,a=P/2-1,C=tri(P-1),T=tri(a);
 if(rankJet(P-1,f)!==C.length||rankJet(a,f)!==T.length)throw Error('rank');
 const S=new Map(),F=new Set();
 for(const [x,y] of tri(l))for(const [u,v] of tri(l-1))S.set(key(x-u,y-v),[x-u,y-v]);
 for(const [x,y] of T)for(const [u,v] of T)F.add(key(x-u,y-v));
 if(S.size!==3*l*l)throw Error('shadow');
 for(const [x,y] of S.values())for(const [u,v] of S.values()){
  if(!F.has(key(x-u,y-v)))throw Error('difference');checks++;
 }
 for(const r of [1,2,16,64,128]){
  const L=3*l*Math.ceil(Math.sqrt(r/3)),b=L+2*l,h=(P-1)*b+1,A=[];
  for(let x=0;x<L;x+=l)for(let y=0;y<L;y+=l)if((x-y)%(3*l)===0)A.push(h+x+b*y);
  const Y=C.map(([x,y])=>x+b*y).concat(A.slice(0,r).flatMap(a=>T.map(([x,y])=>a+x+b*y)));
  if(A.length!==L*L/(3*l*l)||Y.length!==C.length+r*T.length||new Set(Y).size!==Y.length)throw Error('packing');
 }
 console.log({P,full:C.length,half:T.length,shadow:S.size});
}
console.log({checks});
```
