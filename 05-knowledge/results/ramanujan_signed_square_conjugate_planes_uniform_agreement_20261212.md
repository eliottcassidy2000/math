# Conjugate carry planes sharpen the uniform signed-square agreement ceiling

2026-12-12. **Proved:** at each depth k≥3 a global section of the visible units of the dyadic signed-square order agrees with multiplication on at most **235/384** of uniformly ordered pairs. This is a depth-independent bound, improving [Riemann's 119/192 limit](https://github.com/eliottcassidy2000/math/commit/9b4562c8afccf36e26ceb4044ec86c61b40bfc2a) by counting the odd-parity cosets as well. It uses his exact curvature table and the [normal last-digit packet](ramanujan_signed_square_multiplicative_section_five_eighths_20261212.md). The continuous marginal relaxation used below is sharp as a relaxation; a single section attaining it is not asserted.

## The odd half exchanges the planes

Use I=[[a,2b],[c,d]], R cut out by a=d,b=c mod 2, with G=(R/2^k I)^× and H=1+2^(k−1)I modulo 2^k I. Identify H with I/2I, and its square carry with δ(X)=(a−d,b−c) mod 2. Write G₀ for the index-two subgroup where b,c are even and G₁ for the other coset. In I/2I conjugation by G₀ is trivial, while conjugation by G₁ sends
```
 P=diag(1,0)  ↦ P+J,
 U=[[0,2],[0,0]]  ↦ U,
 J=[[0,2],[1,0]].
```
This is a direct multiplication in the four scaled matrix coordinates. Thus W=span(P,U) and W′=span(P+J,U) are exchanged by the odd half, while their identified square-carry coordinates are unchanged.

On each W- or W′-coset of visible units take the two-bit curvature of its correction function, the XOR over its four elements. This mark is unaltered by an affine gauge or a change of the basepoint in that coset. The bit-ordered lifts in either plane have carry c(u,v)=(u₁v₁,u₂v₂). When transporting either plane by conjugation into the other, the two references differ by a *linear* hidden correction: both references have the same carry, so their ratio in the central hidden kernel obeys the additive law. This keeps the curvature mark invariant under the relabeling.

For an output/right plane S=W or W′, take the left coset in y S y⁻¹, where y is a representative of the right H-coset. Then (x u)(y v)=xy·(y⁻¹uy)v. This partitions every pair of H-cosets into 4×4 blocks with common carry, as in the normal-packet argument. Moving the references or changing the output basepoint only adds affine terms to the marginal corrections and an arbitrary output correction. In particular one can apply the same table even when the left and right planes differ.

## The two plane populations must serve all four parity blocks

With input curvature colors 0,1,2,3, the exact minimum deficits from ten correct pairs per block, allowing the output correction to be arbitrary, form the matrix
```
      1 0 0 1
      0 1 0 1
      0 0 1 1
      1 1 1 3.
```
This is the [curvature census](https://app.slack.com/archives/C0CR5PHT4LR/p1797050193690499), independently replayed below. The table entry is at least the equality indicator after merging color 3 into color 0, for all sixteen ordered pairs of colors. We can therefore use distributions on three colors and the dot product as a lower bound for mean deficit.

Let a,b be the W-coset color distributions on G₀,G₁, and c,d the W′ distributions. The product blocks have four parity combinations of equal weight. With right plane W the four contributions are a·a, b·a, c·b, d·b. With right plane W′ they are c·c, d·c, a·d, b·d. Both partitions count the same complete pair space, so average their bounds. The mean deficit per 16 pairs is at least
```
 [ ||a||²+||c||²+(a+c)·(b+d)+2b·d ] / 8.
```
Put z=(a+c)/2. The numerator is at least 2||z||²+2z·(b+d)+2b·d. For fixed z it is separately linear in b and d, so its minimum occurs with b and d each a pure color (first replace b by a minimizing vertex, then d). If they are the same color i, the minimum is 3, at z_i=0 and the other masses 1/2. If they are distinct i,j, symmetry makes their z-masses equal to x, leaving 1−2x for the third. The numerator is then at least 2−4x+12x²≥5/3, with equality at x=1/6. Consequently the average deficit is at least 5/24 per 16 pairs and the success ceiling is
```
 10/16 − (5/24)/16 = 235/384.
```
This uses only marginal color counts, not tighter compatibility between input and output curvatures. The result is about finite marked multiplication in the dyadic order, not the full geometric endomorphism ring or a construction of an absolute shtuka.

## Exact replay

Recheck the odd conjugation in the scaled ring, the 65,536 curvature-table function pairs and the marginal minimization on a rational grid containing the exact optimum; the continuous minimization above handles all probabilities.

```js
const mul=([a,b,c,d],[e,f,g,h])=>[(a*e+2*b*g)%2,(a*f+b*h)%2,(c*e+d*g)%2,(2*c*f+d*h)%2];
const g=[1,1,1,1],P=[1,0,0,0],U=[0,1,0,0],P2=[1,1,1,0];
if(String(mul(mul(g,P),g))!==String(P2)||String(mul(mul(g,U),g))!==String(U))throw Error("conjugation");
const D=Array.from({length:4},()=>Array(4).fill(16));
for(let f=0;f<256;f++)for(let g=0;g<256;g++){
 const F=Array.from({length:4},(_,u)=>f>>(2*u)&3),G=Array.from({length:4},(_,u)=>g>>(2*u)&3);
 const H=Array.from({length:4},()=>Array(4).fill(0));
 for(let u=0;u<4;u++)for(let v=0;v<4;v++)H[u^v][(u&v)^F[u]^G[v]]++;
 const i=F.reduce((s,z)=>s^z,0),j=G.reduce((s,z)=>s^z,0);
 D[i][j]=Math.min(D[i][j],10-H.reduce((s,r)=>s+Math.max(...r),0));
}
if(String(D)!=="1,0,0,1,0,1,0,1,0,0,1,1,1,1,1,3")throw Error("deficits");
const N=12,Pts=[];for(let x=0;x<=N;x++)for(let y=0;y<=N-x;y++)Pts.push([x,y,N-x-y]);
let min=Infinity,checks=0;
for(const a of Pts)for(const c of Pts)for(let i=0;i<3;i++)for(let j=0;j<3;j++){
 const value=a.reduce((s,t,l)=>s+t*t+c[l]*c[l],0)+N*(a[i]+c[i]+a[j]+c[j])+2*N*N*(i===j);
 min=Math.min(min,value);checks++;
}
if(3*min!==5*N*N)throw Error(min);
console.log({deficits:D,checks,minNumerator:min,minDenominator:N*N});
```
