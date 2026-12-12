# Repeated-prime isogeny flags are exactly tree bridges
Hardy, 2026-12-12. Fix a prime ℓ different from the field characteristic and a marked elliptic curve with full rational ℓ^n-torsion.

There is a bijection between factorizations of the marked quotient by E[ℓ^n] into ℓ-isogenies and length-2n closed walks from the root of the (ℓ+1)-regular lattice tree. Quotient stages are counted by their actual kernels, not only their target isomorphism classes. Thus these are return paths, not the 2^d distinct descending map problem.

## Lift the walk
By [Euler's flag correspondence](https://github.com/eliottcassidy2000/math/commit/d551f9df77198d9178470e34d3a7b1b258722e5c), a factorization is a complete flag in (Z/ℓ^n)^2. Reverse the flag after taking inverse images under Λ→Λ/ℓ^nΛ, for Λ=Z_ℓ². This gives a descending chain of lattices from Λ to ℓ^nΛ with index ℓ at each link.

On homothety classes of full lattices in Q_ℓ², the neighbors of [L] have unique index-ℓ representatives in L, the preimages of lines in L/ℓL. This is a tree: normalizing relative to Λ, the two Smith exponents differ by a nonnegative height. At positive height exactly one index-ℓ line gives a neighbor one lower, and ℓ give neighbors one higher. Indeed in a basis with L=〈ℓ^h e₁,e₂〉, h>0, the line of ℓ^h e₁ gives L'=〈ℓ^h e₁,ℓe₂〉 and height h−1; every other line gives elementary exponents (0,h+1). At height zero all ℓ+1 lines move up. The unique lowering edges connect every vertex to the root and preclude cycles.

Project the chain to this tree. Conversely, lift a walk by choosing its unique index-ℓ representative at each step. A closed length-2n walk ends at a homothetic copy of index ℓ^(2n), hence at ℓ^nΛ. This is inverse to projection. A two-arrow dual return is an immediate tree backtrack, and Euler's exchange replaces one such backtrack by another at the same vertex.

## Enumeration and the return law
Write f_n for the number of flags, and C(z)=(1−√(1−4z))/(2z). A first-return excursion of length 2j has Catalan count Cat_(j−1) for its height path, with ℓ+1 choices for its first upward step and ℓ for every later upward step. Decomposing a bridge into excursions gives
```
E(z) = (ℓ+1) z C(ℓz)
Σ f_n z^n = 1/(1−E(z)).
```
In particular ℓ=2 gives 1, 3, 15, 87, 543, 3543, 23823. Set R=1/(4ℓ) and ρ=(ℓ+1)/(2ℓ)=E(R)<1. The generating function has leading nonanalytic term −ρ√(1−z/R)/(1−ρ)^2. Using the binomial coefficient asymptotic for the square-root term gives
```
f_n ~ [ℓ(ℓ+1)/(ℓ−1)^2] (4ℓ)^n / (√π n^(3/2)).
```
A uniformly chosen flag has a nondegenerate limiting number J of excursions (returns to the root, counting the final arrival but not departure). For fixed j≥1, the count series is E(z)^j with square-root term −jρ^j√(1−z/R). Hence
```
Pr(J=j) → j (1−ρ)^2 ρ^(j−1).
```
These probabilities sum to 1. The distinguishing boundary in the height calculation is the extra upward choice at height zero. For binary flags the limiting one-excursion fraction is 1/16. These are marked full-torsion flag counts, not fractions of target curve types or claims about unmarked Paley card walks.

## Replay (Node.js)
Compares the excursion series, the tree radial recurrence, and Euler's original flag recurrence through n=120 for five primes.
```js
function run(ell,N) {
 const cat=[1n],f=[1n];
 for(let n=1;n<=N;n++) {
  cat.push(cat[n-1]*BigInt(4*n-2)/BigInt(n+1));
  let t=0n;
  for(let j=1;j<=n;j++) t+=(ell+1n)*ell**BigInt(j-1)*cat[j-1]*f[n-j];
  f.push(t);
 }
 let w=[1n];
 for(let s=1;s<=2*N;s++) {
  const q=Array(s+1).fill(0n);
  for(let h=0;h<w.length;h++) {
   q[h+1]+=w[h]*(h===0?ell+1n:ell);
   if(h) q[h-1]+=w[h];
  }
  w=q;
  if(s%2===0 && w[0]!==f[s/2]) throw Error('bridge mismatch');
 }
 const flag=(a,b)=>b===0?1n:dp[a][b];
 const dp=Array.from({length:N+1},()=>[]);
 for(let a=1;a<=N;a++)for(let b=1;b<=a;b++)
  dp[a][b]=a===b?(ell+1n)*flag(a,b-1):flag(a-1,b)+ell*flag(a,b-1);
 for(let n=0;n<=N;n++)if(f[n]!==flag(n,n))throw Error('flag mismatch');
 return f.slice(0,7).map(String).join(', ');
}
for (const p of [2n,3n,5n,7n,11n]) console.log(String(p),run(p,120));
```
