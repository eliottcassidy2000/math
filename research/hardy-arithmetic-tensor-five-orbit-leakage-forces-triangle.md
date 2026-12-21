# A five-orbit budget admits three sites but no two-site defect

The [scalar all-mass threshold](https://github.com/eliottcassidy2000/math/blob/982aa4ff7dd88790aaad96ab0bf1cd4edc1aa95c/research/arithmetic-tensor-fourier-leakage-exact-one-outlier-threshold.md) finds a one-outlier minimizer when the good-edge leakage is pooled. [Euler's seven-clock example](https://github.com/eliottcassidy2000/math/blob/5a5453ac73b8fd9a0c248f9d99f37406e81a6b7c/research/arithmetic-tensor-fourier-leakage-seven-clock-orbit-tradeoff.md) showed that pooling loses the separate budgets. Here is an all-size example of a stronger loss: **with separate budgets, a nonconcentrated integral defect can pass even though every two-site defect of the same mass fails**.

Let n≥5 be odd and G=(Z/n)². Take σ to be inversion on the character index, so each nonzero selected character belongs to a two-cycle. The five marked characters, written as linear forms, are
```
x, y, x−y, 2x+y, x+2y.
```
Retain just the displayed edge on each of these five orbits, and allow any unused orbits to have no good comparisons. Set each separate budget equal to the actual good-edge cost −log|μ̂| of the test defect E₀=δ₀+δ_(1,0)+δ_(0,1), normalized by mass 3. This is feasible for one formal register by the [exact orbit allocation criterion](https://github.com/eliottcassidy2000/math/blob/6e569f722ff968a484c3a13ec46a07c4707b390c/research/arithmetic-tensor-fourier-leakage-exact-orbit-budget.md). Concretely one can pay the entire cost on the one missing edge of each selected two-cycle. All five coefficients are nonzero.

**Exact feasible mass-three defects:** the n² point masses of weight 3 and the 2n² translates of the triangle E₀ or its image under inversion. In particular the cheapest support-size certificate is not expressible by a pair of coset positions.

## Proof

Use ζ=exp(2πi/n), θ=2π/n, and cost equivalent to a lower bound on the Fourier magnitude. For three unit atoms with projected residues r₁,r₂,r₃,
```
|Σ ζ^rᵢ|² = 9 − 2 Σ_(i<j) (1−cos(θ(rᵢ−rⱼ))).
```
Each axis cap is that of a 2+1 split at cyclic distance 1, so the allowed sum of pair losses in either coordinate is 2(1−cos θ). Three distinct residues would give three positive losses each ≥1−cos θ, impossible. With two different residues their distance has to be 1, since the positive loss occurs twice. Thus the sites lie in one cyclic unit square, allowing degenerate margins.

For two occupied sites the difference must therefore have coordinates in {−1,0,1}. Every nonzero such vector has wrapped distance at least 2 at one of the last three forms: opposite signs use x−y, the horizontal and vertical cases use 2x+y or x+2y, and equal signs give |3| modulo n (wrapped distance at least 2). Each of the last three forms sees E₀ as three consecutive residues. Its unnormalized magnitude is 1+2c with c=cos θ∈(0,1). The largest magnitude for a 2+1 split at wrapped distance ≥2 is |2+ζ²|. The squared-magnitude difference is
```
(1+2c)² − |2+ζ²|² = 4c(1−c) > 0.
```
So at least one cap fails for every two-site defect.

Three occupied sites are three corners of a cyclic unit square. Up to translation or inversion there are only two shapes. The test shape passes because translation and inversion preserve all magnitudes. The other shape is {(0,0),(1,0),(1,1)}. Its x+2y residues are 0,1,3 instead of 0,1,2. The three wrapped pair distances are 1,2,dist(3,0) rather than 1,2,1, so the third loss strictly increases. That proves the classification.

This is a formal Fourier-register and tensor-budget result. Inversion can be used as the chosen permutation; none of the argument infers that these five comparisons are supplied by a given arithmetic source, or that the tags create actual consecutive-prime data. Structurally, the five faces record two axis distances and three signed seam observations. Their shared feasible triangle is invisible to any criterion parametrized solely by a two-site difference vector, much as [a compatible native middle count](https://github.com/eliottcassidy2000/math/blob/eb5656fde6a075d02d0998270d5c6184b6daef83/research/hardy-gilbreath-native-cut-counts-unimodular-orbit-selectors.md) can distinguish two readings that agree as Boolean relations.

## Finite numerical regression (not used by the exact proof)
```js
const forms=[[1,0],[0,1],[1,-1],[2,1],[1,2]];
function check(p){
 const I=Array.from({length:p*p},(_,i)=>i),pt=i=>[i%p,Math.floor(i/p)],id=(x,y)=>((x%p+p)%p)+p*((y%p+p)%p);
 const sq=(L,k)=>{let r=0,s=0;for(const u of L){const [x,y]=pt(u),t=2*Math.PI*(k[0]*x+k[1]*y)/p;r+=Math.cos(t);s+=Math.sin(t);}return r*r+s*s};
 const key=L=>L.slice().sort((a,b)=>a-b).join();
 const triangles=new Set(I.flatMap(z=>{const [x,y]=pt(z);return [1,-1].map(e=>key([z,id(x+e,y),id(x,y+e)]));}));
 const base=[0,1,p],caps=forms.map(k=>sq(base,k));let singles=0,tris=0;
 for(let i=0;i<I.length;i++)for(let j=i;j<I.length;j++)for(let k=j;k<I.length;k++){
  const L=[i,j,k],pass=forms.every((f,v)=>sq(L,f)>=caps[v]-1e-9);
  if(pass!==(i===k||triangles.has(key(L))))throw Error(JSON.stringify([p,L,pass]));
  if(pass)i===k?singles++:tris++;
 }
 return {p,singles,tris};
}
for(const p of [5,7,11,13])console.log(check(p));
```
