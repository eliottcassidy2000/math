# A rank-five null frame composes to height 2k/5+O(1)

For the full two-sided binary palette on the original 2^k−1 coordinate axes, there is an optimal-rank integral projection of entry height **(2/5)k+O(1)**. At ranks k=5m with m≥2 the explicit bound is **2m**, with no auxiliary axes. This improves the previous general construction of height ceil(k/2); the [linear Walsh lower bound](https://github.com/eliottcassidy2000/absolute-shtuka/blob/cb442870066d75981445d897c4f50bef74d9a091/research/weil-full-cube-height-walsh-rank-lower-bound.md) does not show optimality of the new constant.

The extra ingredient is a **null companion** to [Littlewood's height-two rank-five certificate](https://github.com/eliottcassidy2000/absolute-shtuka/blob/71f0c6e113821f826ed1bad727adfe2f7a8f25dd/research/littlewood-full-cube-rank-five-exact-height-two.md). It has the same optimal-rank palettes but its paired sum is zero, not I. Both companions have every cross entry bounded by two against the same primal palette.

## A product compiler that preserves pairings and adds heights

For each block j choose a primal family a_j(u), a marked dual family b_j(u), and a null dual family c_j(u), with u running over all binary supports including zero. All three families vanish at zero, and each enumerates the supports once. Index the primal and null families so both have support exactly u. The marked family may permute supports. Assume
```
Σ_u a_j(u)b_j(u)^T=I,     Σ_u a_j(u)c_j(u)^T=0.
```
Use at least three blocks. The global primal label for a tuple u is the concatenation of a_j(u_j). In a baseline global dual label, set block j to
```
c_j(u_j) · ∏_(l≠j) (-1)^(first bit of u_l).
```
For a tuple supported only in block j, replace its jth dual block by b_j(u_j) instead. The zero tuple is unchanged and is removed at the end.

The baseline contributes zero to every block of the paired sum. On a diagonal block a transverse bit sums its sign to zero. On an off-diagonal block (i,j) there is a third block l≠i,j whose free bit does exactly the same. Each switched axis then adds I in its own diagonal block: its old contribution was the null sum, its new contribution is the marked sum, and its other primal coordinates are zero. Thus the complete paired sum is I over the integers.

Off the axes every dual support is unchanged. On each axis the marked bank permutes that axis's nonzero supports, so no support repeats or disappears. In both banks two different supports have a unit 2×2 minor, regardless of signs. Hence all named axes and pairs survive at every prime on both sides. The global height is at most the sum of the block heights: each row–column dot product is a sum of allowed block dot products, whether a block uses the marked or the null bank.

## Exact rank-five null certificate

In the following executable certificate, A and B reproduce the cited rank-five bank. C is the new null bank, with support in ordinary binary order. Every entry of either mixed array A·B or A·C in the following test means a dot product of a named column and a named row, not the sum defining the pairing. Complete replay (including the 15-dimensional identity) does not need to search any signs.

```js
const parse=s=>s.split(" ").map(t=>[...t].map(x=>x==="+"?1:x==="-"?-1:0));
const A=parse("+0000 0-000 +-000 00+00 -0+00 0-+00 --+00 000-0 +00+0 0-0-0 -+0+0 00-+0 -0+-0 0---0 -+-+0 0000- +000- 0+00+ -+00- 00+0- -0+0- 0-+0+ +--0+ 000+- -00-- 0+0+- +-0-+ 00--+ +0-++ 0---+ +-+-+");
const B=parse("++000 0++00 +0000 -0-00 00-00 0-000 -+--0 000-- +00-0 0-0-0 +-0+0 00-+0 +0++0 0--+0 ---00 0000+ -000- 0+00+ +-00- 00-0+ +0+0- 0-+0- +--0- 000+0 -00++ 0-0-- +-0+- 00--- -0+++ 0++-+ ---++");
const C=parse("-0000 0-000 -+000 00+00 +0+00 0--00 ---00 000-0 -00-0 0+0-0 ++0-0 00++0 -0++0 0-++0 ---+0 0000- +000+ 0-00- --00+ 00+0- +0-0- 0++0+ +--0- 000-- -00++ 0-0++ +-0+- 00--- -0+++ 0++-+ ---++");
const supp=v=>v.reduce((s,x,i)=>s|(x!==0?1<<i:0),0);
for(const X of [A,B,C])if(new Set(X.map(supp)).size!==31||X.some(a=>!supp(a)))throw Error("palette");
if(C.some((x,j)=>supp(x)!==j+1)||A.some((x,j)=>supp(x)!==j+1))throw Error("index");
for(const [Y,isId] of [[B,true],[C,false]]){
 for(let i=0;i<5;i++)for(let j=0;j<5;j++)
  if(A.reduce((s,x,h)=>s+x[i]*Y[h][j],0)!==Number(isId&&i===j))throw Error("pairing");
 for(const a of A)for(const b of Y)if(Math.abs(a.reduce((s,x,i)=>s+x*b[i],0))>2)throw Error("height");
}
const z=[0,0,0,0,0];
const AA=[z,...A],BB=[z,...B],CC=[z,...C];
const M=Array.from({length:15},()=>Array(15).fill(0)),seen=new Set();
for(let u=0;u<32768;u++){
 const U=[u&31,u>>5&31,u>>10],a=U.flatMap(x=>AA[x]);
 const b=U.flatMap((x,i)=>{const o=U.filter((_,j)=>j!==i);
  return o.every(y=>y===0)?BB[x]:CC[x].map(v=>((o[0]^o[1])&1)?-v:v);});
 const s=supp(b);if(seen.has(s))throw Error("product palette");seen.add(s);
 for(let i=0;i<15;i++)for(let j=0;j<15;j++)M[i][j]+=a[i]*b[j];
}
if(M.some((r,i)=>r.some((v,j)=>v!==Number(i===j))))throw Error("product pairing");
```

### Two blocks already suffice

There is also a signed first-moment cancellation for A: the following signs in binary support order satisfy Σ ε(u)a(u)=0, with ε(0)=1:
```
--++--++++---+++-++-++++-+-+--+
```
In a two-block baseline use ε(u₂)c(u₁), ε(u₁)c(u₂). The diagonal paired blocks vanish by the null identity. The off-diagonal blocks each factor through Σ ε(u)a(u)=0. The two axis switches still add the two identities. Thus **rank ten has height at most four** on its original 1,023 axes. This only needs the extra first-moment identity for the two-block case; it is checked below by five integer sums.
```js
const eps=[..."--++--++++---+++-++-++++-+-+--+"].map(x=>x==="+"?1:-1);
for(let i=0;i<5;i++)if(A.reduce((s,a,j)=>s+eps[j]*a[i],0))throw Error("first moment");
```

For k=5m, use m copies of these banks. For k=5m+r with 1≤r≤4 and m≥3, use m−1 such blocks and a remaining block of size 5+r. On that block the [binary/signed full-cube construction](https://github.com/eliottcassidy2000/absolute-shtuka/blob/89c0bd958d4f992ff62c18b08cfc98d3de865588/research/full-binary-cube-two-sided-integral-projection-without-padding.md) supplies a marked bank. A same-support binary null bank with the global sign (−1)^|u| has paired sum zero because every coordinate product has degree at most two. For this final block the null dot-product bound is at most 5+r, so its contribution is bounded independently of k. No assertion that every small rank attains this asymptotic slope follows.

The zero companion is a different use of the alternating-cube mechanism from [the saturated multipartite parity construction](https://github.com/eliottcassidy2000/math/blob/95f092561d1bd27286256b889518b7f7de62149b/research/cauchy-two-sided-saturated-multipartite-all-parity-budgets.md): it now cancels cross-block terms while keeping a genuine bounded-dot palette on both sides.
