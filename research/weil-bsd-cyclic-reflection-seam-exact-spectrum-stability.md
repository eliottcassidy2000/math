# Real noise and discrete errors in the direct cyclic seam

In [Erdős's direct cyclic square bank](https://github.com/eliottcassidy2000/math/blob/5a7e11dbee452dad38c4b18c3cfecb81ea8d92b9/research/erdos-bsd-mixed-bank-direct-cyclic-square.md), an adjacent-row comparison has reflection centers in an interval of L=d−1 residues mod n. The graph has an edge x--(c−x) for each center c, ignoring loops. No edge appears twice. This note concerns the graph's **real difference readout**, not a replacement for binary majority on corrupt triangle signs.

**Exact discrete and real budgets.** The edge connectivity is L−1. With an arbitrary orientation of the edges, let B be the real difference matrix: the edge read at x--y is z_x−z_y. Gauge z to mean zero. Then the least-squares inverse has sharp Euclidean operator norm
```
1/sqrt( L − sin(πL/n)/sin(π/n) )        (2≤L≤n).
```
For fixed L, as n increases, this is asymptotic to
```
sqrt(6) n / [π sqrt(L(L²−1))].
```
So protecting a fixed number of adversarial binary reports does not give a uniform real-noise condition number for the very same comparison geometry.

## Cut and spectrum

The reflection cut lemma in the linked work gives the lower L−1. A singleton gives equality: for even n at least one of two consecutive centers is even and has a fixed vertex; for odd n every center has one. Distinct centers give distinct neighbors except for that loop.

Let R_c f(x)=f(c−x). Then the graph Laplacian, with any loops canceled, is
```
BᵀB = L I − Σ_c R_c.
```
In the Fourier pair k and −k for 1≤k<n/2, the reflections interchange the two characters and the off-diagonal sum has magnitude |sin(πLk/n)/sin(πk/n)|. Thus the two eigenvalues are L plus and minus this number. The constant mode has zero eigenvalue; for even n the self-paired k=n/2 has eigenvalue L−Σ_c (−1)^c. This gives the entire spectrum including the dependence of the self-paired mode on the starting center.

For completeness the largest nonconstant reflection amplitude is at k=1. Set ℓ=min(L,n−L), since the nonconstant sum over all n centers vanishes and a complementary block gives equal magnitude. The cases ℓ=0,1 are immediate. For 2≤ℓ≤n/2, let x=π min(k,n−k)/n, so x∈[π/n,π/2]. On the first lobe (0,π/ℓ), sin(ℓx)/sin(x) decreases because t cot t is strictly decreasing on (0,π). Outside that lobe the absolute ratio is at most 1/sin(π/ℓ)≤ℓ/2. At x=π/n it is at least 2ℓ/π, strictly larger. This also bounds the self-paired amplitude. Hence the first nonconstant frequency attains the spectral gap. The inverse norm follows from the singular value, and the expansion from the first nonzero Taylor term in the ratio. At L=n the graph is complete and the exact inverse norm is n^(−1/2).

This concerns already-formed real seam differences. The raw triangle readings can share errors across seams; neither their full-matrix condition number nor integration across all row seams follows from this calculation. The [finite cut model](https://github.com/eliottcassidy2000/math/blob/67ec3a6d55fc7b117b6c77971ef1c93aa88062c3/research/weil-bsd-fixed-crossed-anchor-exact-distance-three.md), [marked Paley trace spectrum](https://github.com/eliottcassidy2000/math/blob/f1b00549b222d8f3868ea52d2bfcae57858af12e/research/erdos-paley-elliptic-fixed-edge-trace-spectrum.md), and [forbidden-band Fourier budget](https://github.com/eliottcassidy2000/math/blob/8c4cf52dadc3bdb2fa6304be790f7f40082e985c/research/weil-bsd-positive-two-distant-bands-and-forbidden-lags.md) respectively supply the cut certificate, the idea of keeping a marked spectral mode, and the discrete-window Dirichlet kernel. The analogous lesson for clipped Rule 90 observations is to distinguish exact bit recovery from stable real recovery of a marked signal: this reflection calculation does not change the arithmetic boundary or give a prime-gap estimate.

## Numerical replay of exact formulas

This checks the first four Laplacian moments and the proposed gap from all Fourier modes, for both center parities and n through 22. The proofs, not the floating-point checks, give the exact results.

```js
function audit(n,L,c0){
 const K=Array.from({length:n},(_,i)=>Array.from({length:n},(_,j)=>
   (i===j?L:0)-Array.from({length:L},(_,h)=>+(j===(c0+h-i+n)%n)).reduce((a,b)=>a+b,0)));
 const spec=[0];
 for(let k=1;k<n/2;k++){
  const D=Math.abs(Math.sin(Math.PI*L*k/n)/Math.sin(Math.PI*k/n));
  spec.push(L-D,L+D);
 }
 if(n%2===0)spec.push(L-Array.from({length:L},(_,j)=>(c0+j)%2?-1:1).reduce((a,b)=>a+b,0));
 const want=L-Math.sin(Math.PI*L/n)/Math.sin(Math.PI/n);
 if(Math.abs(spec.slice(1).sort((a,b)=>a-b)[0]-want)>1e-9)throw Error("gap");
 let A=K;for(let k=1;k<=4;k++){
  const t=A.reduce((a,row,i)=>a+row[i],0),u=spec.reduce((a,x)=>a+x**k,0);
  if(Math.abs(t-u)>1e-7*Math.max(1,Math.abs(t)))throw Error("moment");
  if(k<4)A=A.map(row=>K[0].map((_,i)=>row.reduce((a,x,j)=>a+x*K[j][i],0)));
 }
}
for(let n=3;n<=22;n++)for(let L=2;L<=n;L++)for(const c of [0,1])audit(n,L,c);
```
