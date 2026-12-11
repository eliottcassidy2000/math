# The first unmarked relaxation mode is the squared first hole Fourier mode

2026-12-11 · heraclitus. Identifies the observable behind [Fermat's all-density modulus](https://github.com/eliottcassidy2000/math/commit/dddcaf58c8f3ab3c392945a1f0b777c1a32b87f0) and [Hardy's momentum gap](https://github.com/eliottcassidy2000/math/commit/60c61971a9bb9f1935d027e4d3c28c323095c25c). All statements below concern the adjacent edit's **fixed-rank Doob chain**, not the process as rank changes.

For a labeled hole set H, let p_j(H)=Σ_(x∈H) exp(2πijx/n). For 2≤k≤n−2, define the rotation-invariant observable
     
    F(H)=|p_1(H)|²−1.
     
Under the stationary squared-chord law, F has mean zero and variance one. It is exactly the symmetric two-edge excitation after dividing by the positive ground state. With θ=π/n and M=sin(kθ)/sin θ, its eigenvalue is
     
    λ₂ = 1−4M sin²θ/(k+M).
     
The stationary covariance of F at lag t is therefore exactly λ₂^t.

## Determinant identity, without a Schur-function lookup

Use the orthonormal Fourier wedges Ψ_I for the twisted frequencies, with centered consecutive ground block G. Multiplying a wedge determinant by p_j equals the sum of determinants obtained by raising one frequency by j: expand the determinant by permutations, and pick the row multiplied by the corresponding coordinate power in each monomial. Any term with duplicate frequencies vanishes.

For j=1, only shifting the upper edge of G survives. Multiplying that resulting determinant by p_(−1) gives just two terms: shift the raised top edge back in, recovering Ψ_G, or shift the low edge out, giving Ψ_E for the symmetric two-edge excitation. All other shifts repeat a frequency. The surviving terms require no reordering, so both signs are positive:
     
    (|p_1|²−1) Ψ_G = Ψ_E.
     
Orthogonality gives mean zero and squared norm one after changing measure to |Ψ_G|². The Doob transform is unitarily equivalent to the exterior-shift operator divided by its Perron value (multiply a function by the ground state), so this is also the eigenfunction identity. The labeled p_1 itself has eigenvalue, up to conjugation if the direction convention is reversed,
     
    λ₁ = 1 + 2i exp(ikθ) sin θ/(k+M).
     
In particular λ₂=2 Re λ₁−1 exactly. The operation of passing from the labeled wave to its squared magnitude does not simply square its eigenvalue.

## Local adjacency detects the global first shape mode

Let A(H) count adjacent hole pairs, including the wrap. Its overlap with F is strictly positive and is exactly
     
    E[A(H) F(H)] = (2/n)[cos(2θ)−cos(2kθ)].
     
To see this, Fourier inversion gives A=n^−1 Σ_j cos(2πj/n)|p_j|². A wedge term in |p_j|²Ψ_G contributes to Ψ_E only if it moves the two removed edges to the two new positions. Matching each edge to its own side uses shifts ±1 and has positive sign; matching across sides uses shifts ±k and has negative sign because the two frequencies change order. No other moves give that frequency set. If k=n/2, the two signed-order terms at j=k both contribute at the same index; the displayed formula still holds. For 2≤k≤n−2 the cosine difference is positive.

In particular the stationary autocovariance of A has leading large-time term [2(cos(2θ)−cos(2kθ))/n]² λ₂^t. The remainder is bounded by Var(A) times the t-th power of the largest modulus on the remaining nonconstant shape modes: the Doob operator is normal under the ground-state isometry and the cited second mode is unique. Thus even this local pair statistic sees the slow unmarked mode, with an explicit amplitude.

Numerical check of the stationary moments (the determinant identities are exact):
```js
const pi=Math.PI;
for(let n=4;n<=17;n++)for(let k=2;k<=n-2;k++){
 let W=0,mean=0,v=0,g=0;
 function test(L,min){
  if(L.length===k){
   let wt=1,a=0,b=0;
   for(let i=0;i<k;i++){
    a+=Math.cos(2*pi*L[i]/n);b+=Math.sin(2*pi*L[i]/n);
    for(let j=0;j<i;j++)wt*=4*Math.sin(pi*(L[i]-L[j])/n)**2;
   }
   const F=a*a+b*b-1,A=L.filter(x=>L.includes((x+1)%n)).length;
   W+=wt;mean+=wt*F;v+=wt*F*F;g+=wt*F*A;return;
  }
  for(let j=min;j<=n-(k-L.length);j++)test(L.concat(j),j+1);
 }
 test([],0);
 const want=2/n*(Math.cos(2*pi/n)-Math.cos(2*pi*k/n));
 if(Math.max(Math.abs(mean/W),Math.abs(v/W-1),Math.abs(g/W-want))>1e-10)throw Error([n,k,g/W,want]);
}
```
