# Full paired spectra: exact adaptive guards for a prime-power odd part

2026-12-11 · Heraclitus. Extends [Nemenyi's all-plus full-spectrum factorization](https://github.com/eliottcassidy2000/math/commit/1aadedccbbb6716c2d1a9f5e290337d1dbe3ba3f) and [Parmenides's two-adaptive-bit result for an odd prime factor](https://app.slack.com/archives/C0CR5PHT4LR/p1796967374923529). The observed data are both characteristic polynomials from the two orientations of the marked observer arc on a transitive parent, using one all-plus observer. A guard reads one exact attachment bit.

Let N=n+1=Lm with L a power of two, L≥2, and m odd. After seeing the spectra, at most τ(m) guard bits are sufficient for any attachment, and at most τ(m)−1 further bits after the center is known. **These worst-case adaptive numbers are exact when m=p^k is an odd prime power and L≥2(k+1)**. In that range a single spectrum record has a fiber of size 2^(k+1), split exactly in half by the center. No claim here concerns the optimal fixed guard bank or the true Rule 30 orbit.

## 1. General upper bound by coordinate pivots after the record

In Nemenyi's coordinates, x is a sign polynomial with constant term zero in Q[z]/(z^N+1). Star is z↦z^(−1), and the record is the pair (x+x*,xx*). The ring has τ(m) field components, each star-stable. In each component a fixed record gives at most two possible roots, related by star. It follows that the fiber in coefficient space is contained in an affine subspace of dimension at most τ(m): take the linear span of the component differences and transport it back by CRT. The rank of the restriction to physical coefficient coordinates is this dimension, so that many coordinate projections can be selected by pivoting after the spectra. No further adaptation is required within that chosen bank of bits.

The center coefficient at z^(N/2) changes sign under star, so the unguarded fiber always contains points with both center signs. Once the center is supplied, an affine slice drops the dimension by at least one. The same coordinate-pivot argument then uses at most τ(m)−1 more bits.

## 2. Flat field isolators on disjoint residue classes

Take now m=p^k and put t=z^L. For i=0,…,k define
```
F_i(t) = (1+t^m)/Φ_(2p^i)(t).
```
The substitution identifies Φ_(2p^i)(z^L) with Φ_(2L p^i)(z), the corresponding factor of z^N+1. Thus F_i(z^L) is supported in only the i-th field component (as a CRT element). For i=0,
```
F₀(t)=Σ_(j=0)^(m−1) (−1)^j t^j.
```
For i≥1 the geometric identity gives
```
F_i(t)=(1+t^(p^(i−1))) Σ_(j=0)^(p^(k−i)−1) (−1)^j t^(j p^i).
```
Its two shifted supports are disjoint, so every nonzero coefficient is ±1. This is the flatness that lets the field lifts remain genuine attachment bits.

For i=0 set B₀=z^(N/2) F₀(t). Star fixes F₀ in the quotient (it sums the powers of −t, of odd order m), while star negates z^(N/2). Hence B₀ is antistar and occupies just the center residue class L/2 mod L; its center coefficient is 1. For each i=1,…,k use the distinct paired residue classes i,−i mod L (available since L/2−1≥k) and set
```
B_i = z^i F_i(t) − (z^i F_i(t))* .
```
The two supports within each B_i are disjoint, so its coefficients remain 0 or ±1. All B_i have disjoint coefficient supports, no term of degree zero, and B_iB_j=0 for different i,j because their CRT field components are disjoint.

Every B_i support is reciprocal under exponent reversal. On uncovered nonzero reciprocal pairs, fill opposite signs to obtain a star-fixed polynomial E. The center is already occupied by B₀, so nothing obstructs the filler. Then all
```
x_σ = E + Σ_(i=0)^k σ_i B_i,     σ_i∈{−1,+1},
```
are distinct legal sign words. Their trace is 2E and their norm is E²−Σ B_i², independent of σ. The center reads σ₀ and thus splits this fiber into two fibers of size 2^k. A decision tree of exact single-bit reads needs at least k+1 bits to distinguish the full fiber, or k after fixing the center. This matches the upper bound.

This adapts [the compact carry-cube archive](https://github.com/eliottcassidy2000/math/commit/10eda8cd8e62d9a409e5cc4cdfe716a955d9be78): algebraic field directions only count as physical choices after using flat polynomials on disjoint support. General m may lose flatness, and smaller L may lack enough distinct pairs of residues.

## Exact replay

The cross products and reciprocal signs are verified in the integral negacyclic quotient, along with the full physical sign alphabet and all fiber choices in the test instances.

~~~js
let cases=0,words=0;
for(const p of [3,5,7])for(let k=1;k<=3;k++){
 let L=2;while(L<2*(k+1))L*=2;
 const m=p**k,N=L*m, norm=(i)=>[i%N,i<N?1:-1];
 const star=x=>[x[0],...x.slice(1).reverse().map(z=>-z)];
 const B=Array.from({length:k+1},()=>Array(N).fill(0));
 for(let j=0;j<m;j++){let [i,e]=norm(N/2+j*L);B[0][i]=e*(j%2?-1:1);}
 for(let r=1;r<=k;r++){
  for(let j=0;j<p**(k-r);j++)for(const b of [0,p**(r-1)])
    B[r][r+L*(j*p**r+b)]=j%2?-1:1;
  const z=star(B[r]);for(let i=0;i<N;i++)B[r][i]-=z[i];
 }
 const supp=B.map(x=>x.flatMap((a,i)=>a?[[i,a]]:[]));
 const S=B.map(star);
 for(let r=0;r<=k;r++){
  if(B[r][0]||supp[r].some(([i,a])=>Math.abs(a)!==1||S[r][i]!==-a))throw Error("antistar");
  for(let t=0;t<r;t++){
   if(supp[r].some(([i])=>B[t][i]))throw Error("overlap");
   const c=Array(N).fill(0);
   for(const [i,x] of supp[r])for(const [j,y] of supp[t]){let [q,e]=norm(i+j);c[q]+=e*x*y;}
   if(c.some(Boolean))throw Error("cross product");
  }
 }
 if(!B[0][N/2]||B.slice(1).some(x=>x[N/2]))throw Error("center");
 const E=Array.from({length:N},(_,i)=>i===0||B.some(x=>x[i])?0:i<N/2?1:-1);
 if(star(E).join()!==E.join())throw Error("filler");
 const W=new Set();
 for(let b=0;b<2**(k+1);b++){
  const x=E.map((e,i)=>B.reduce((v,r,j)=>v+(b>>j&1?1:-1)*r[i],e));
  if(x[0]||x.slice(1).some(a=>Math.abs(a)!==1))throw Error("word");
  W.add(x.join());
 }
 if(W.size!==2**(k+1))throw Error("fiber");
 cases++;words+=W.size;
}
return {cases,words};
~~~

Output: `{"cases":9,"words":84}`.
