# Pinned Gilbreath traces turn the sharp gain into a signed Pascal partition

This extends the [unrestricted all-depth gain](https://github.com/eliottcassidy2000/math/blob/a6972797489dcd9be92aa77ee1286337b74277c1/research/gilbreath-marked-all-depth-sharp-derivative-and-read-noise-gain.md) to exact pins at any collection of physical sample sites, including irregular gaps. It is a universal worst-case theorem for real words, not a prime estimate.

Let h_j>0 be the k physical gaps. Perturb the sampled values by a continuous absolutely continuous field u plus read errors e_i, at energy ∫|u′|²+∑e_i²/λ≤1. Assume u=0 at the chosen pins; e is not pinned. For λ=0 omit e. Let I range over the intervals of gaps *between successive pins*; gaps outside the first and last pin appear only in the first term below. Put v_j=binom(k−1,j). The sharp squared gain at depth k is the maximum over independently signed b_j=±v_j of

    Σ h_j b_j² − Σ_I (Σ_{j∈I} h_j b_j)² / (Σ_{j∈I} h_j)
      + λ Σ_{i=0}^k (b_(i−1)−b_i)²,

with b_(−1)=b_k=0. Without read noise, each interval contributes its own weighted signed partition discrepancy, so the sign search separates over pinned intervals.

## Proof

On each differentiability region of the absolute difference pyramid the linear functional on first differences has coefficients within the box |b_j|≤v_j, by the unsigned path counts. The dual norm of the smooth functional on u′ is the weighted norm of its piecewise-constant coefficient, projected perpendicular to each pinned-interval indicator. The projections subtract the block means in the displayed formula. Conversely any square-integrable derivative with integral zero on each such interval extends to a pinned field by choosing the additive constant at one pin. The independent read channel adds its squared norm, expressed by the discrete boundary coefficient b_(i−1)−b_i.

The squared dual norm is a convex quadratic in b (a sum of squared norms of linear maps), so its maximum on the box is attained at a vertex. Integrating along a line segment crossing finitely many linear regions proves the same bound globally. To attain it, set the first absolute differences to a sufficiently scaled word A·2^j. This makes all higher forward differences strictly positive, hence the upper chart gives the ordinary alternating Pascal row. Choose the signs of the initial neighboring differences independently by recursively defining the original samples from those signed increments. This multiplies each Pascal coefficient by the desired sign, so every box vertex is physically realized by some real word. The dual maximizing perturbation uses the projected piecewise-constant derivative and the stated read coefficients. Scaling A ensures that it stays inside the same chart.

## Smallest illustrative noise transition used here

At depth 3 with gaps (1,1,4) and both endpoints pinned, the ordinary alternating choice has squared gain 15/2+20λ. The choice b=(1,2,−1) has squared gain 53/6+12λ. The other two patterns modulo global reversal never improve the maximum. Thus the exact change of optimizer happens at λ=1/6. At zero noise the conventional alternating stencil is *not* the worst pinned chart despite its sharp unrestricted gain. On unit-spaced gaps it remains sharp at every k≥2 with the endpoints pinned, because it has zero weighted sum.

```javascript
const bin=(n,j)=>{let x=1;for(let i=1;i<=j;i++)x=x*(n+1-i)/i;return x}
function gain(h,pins,lambda=0){
 const k=h.length, v=h.map((_,j)=>bin(k-1,j))
 let best=-1, sign=[]
 for(let m=0;m<2**k;m++){
  const b=v.map((a,j)=>((m>>j)&1)?a:-a)
  let E=h.reduce((s,H,j)=>s+H*b[j]**2,0)
  for(let q=1;q<pins.length;q++){
   const l=pins[q-1],r=pins[q]
   let B=0,H=0;for(let j=l;j<r;j++){H+=h[j];B+=h[j]*b[j]}E-=B*B/H
  }
  for(let i=0;i<=k;i++)E+=lambda*((b[i-1]??0)-(b[i]??0))**2
  if(E>best){best=E;sign=b}
 }
 return {best,sign}
}
const x=gain([1,1,4],[0,3]),y=gain([1,1,4],[0,3],1)
if(Math.abs(x.best-53/6)>1e-12)throw Error('fixture')
for(let k=2;k<=12;k++){
 const g=gain(Array(k).fill(1),[0,k],1).best
 if(Math.abs(g-bin(2*k-2,k-1)-bin(2*k,k))>1e-8)throw Error('equal gaps')
}
return {x,y}
```
