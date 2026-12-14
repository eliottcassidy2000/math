# Tournament-only registered spectra: parity fibers and the mod-four repair

Restrict the [size-dividing field fiber classification](https://github.com/eliottcassidy2000/math/commit/64fec9cd84ff0d9239101f8e3ce9d8e68b854de3) to actual tournaments, not all binary matrices. Interpret the registered characteristic polynomials over F₂. Write c=A1 for the vector of outdegree parities, and let switching by u mean reversing exactly the arcs across its binary cut.

* Odd n: every labeled tournament is determined by the first two coefficients of all registered polynomials.
* n≡2 mod4: the fiber consists of the original tournament and its switch by c, and these are distinct.
* n≡0 mod4: nonconstant c gives a singleton, while constant c gives the entire cut-switching class, of size 2^(n−1).

For even n, the total σ=n(n−1)/2 mod 2 and the indegree parity vector is 1+c. For n≡2, σ=1 and c is nonconstant (a constant vector on an even number of sites has sum zero). Apply the unit-total family in the cited classification: I+J conjugation changes A_ij by c_i+c_j since the diagonal constant 1+σ vanishes, proving the claimed switch. For n≡0 and varying c, the same conjugation is the only other member of the ambient field fiber, but now changes each diagonal entry by 1, so is not a tournament. For n≡0 and constant c, the constant end-margin scalars differ by 1. The ambient fiber consists of additive changes u1ᵀ+1vᵀ, and the zero diagonal says u=v. Both possible sums of u are admitted because the two allowed sums are 0 and 1. These are precisely the cut switches, with u and u+1 giving the same switch.

For odd n, the constant line and sum-zero space split orthogonally. Registered traces recover the constant and sum-zero diagonal blocks of A; subtracting the diagonal-block term in the second coefficient recovers the outer product of the two off-diagonal blocks by the permutation-difference span (the fixed pivot swap provides rank-one zero-sum differences). Now A+Aᵀ=J+I has zero off-diagonal blocks in this decomposition, so the two off-diagonal blocks of A are adjoints. In the standard coordinates their product is vvᵀ on the sum-zero space, for the centered margin vector v. The standard bilinear pairing is nondegenerate on that space. Thus the operator gives the same ambient matrix vvᵀ, whose diagonal recovers v entrywise over F₂. This also treats v=0. Hence the entire tournament is recovered.

## Two bits suffice for path counts, and one can fail even with all coefficients

Modulo four the single traces for the anchored 3-cycle registrations already give the exact integers 0,1,2,3. By the [path-selector theorem](https://github.com/eliottcassidy2000/abstract-structures/commit/eb3d51aa0800bc0c31a0fe58003636b401962133), they recover the entire labeled simple-path polynomial. Modulo two, even *all* coefficients may fail. At n=6 take the transitive orientation and switch its alternating parity sites: its count becomes 41 instead of 1. At n=8 the lexicographic upper-triangle mask 42 (least significant bit first, 1 means i→j for i<j) has all outdegrees odd. Switching vertex 2 gives 165 paths instead of 31, without changing any registered spectrum over F₂.

This identifies a field-specific information loss, not merely loss from reading too few polynomial coefficients. The always-safe cyclic rotation from exact triangle traces is different from the larger mod-two cut-switching action, which can change the Chan–Pak observable.

```js
function make(n,m){
 const A=Array.from({length:n},()=>Array(n).fill(0)); let k=0;
 for(let i=0;i<n;i++)for(let j=i+1;j<n;j++){A[i][j]=(m>>k++)&1;A[j][i]=1-A[i][j]}
 return A
}
function switchAt(A,v){return A.map((r,i)=>r.map((x,j)=>x^v[i]^v[j]))}
function H(A){
 const n=A.length,d=Array.from({length:1<<n},()=>Array(n).fill(0));
 for(let i=0;i<n;i++)d[1<<i][i]=1;
 for(let s=1;s<1<<n;s++)for(let i=0;i<n;i++)if(s>>i&1)
   for(let j=0;j<n;j++)if(!(s>>j&1)&&A[i][j])d[s|1<<j][j]+=d[s][i];
 return d.at(-1).reduce((a,b)=>a+b,0);
}
let A=make(6,0),B=make(8,42),c=A.map(r=>r.reduce((a,b)=>a^b,0));
if(B.some(r=>r.reduce((a,b)=>a^b,0)!==1))throw Error('not constant parity');
if(JSON.stringify([H(A),H(switchAt(A,c)),H(B),H(switchAt(B,[0,0,1,0,0,0,0,0]))])!=='[1,41,31,165]')throw Error('path counts');
```

## Labeled census and a mixed trace/geometry repair

Let N=binom(n,2). At even order the vector of outdegree parities ranges uniformly over its affine hyperplane of prescribed total: flipping an edge adds e_i+e_j, and these span the even-sum subspace. Thus for n≡0 mod4 there are 2^(N−n+2) boards in the large fibers, making 2^(N−2n+3) such fibers. The remaining 2^N−2^(N−n+2) boards are singleton fibers. At n≡2 mod4 there are exactly 2^(N−1) pairs, and at odd n there are 2^N singletons.

Instead of obtaining the second bit by working modulo 4, one can keep the parity trace and add one geometric flag for each anchored triangle: was it cyclic? The cyclic traces are exactly 0 and 3; the transitive traces are 1 and 2. This one flag encodes the missing bit exactly, so the reconstruction of the entire labeled path polynomial is unchanged. In particular, among two cut-equivalent tournaments, equal *anchored* triangle cyclicity is already equivalent to an exact trace match and hence to the safe cyclic reordering of strong components. No full lift of the registered characteristic polynomials is required.
