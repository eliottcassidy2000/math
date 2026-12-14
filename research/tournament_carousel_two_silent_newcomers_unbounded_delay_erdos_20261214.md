# Arbitrarily late spectral detection by two individually silent newcomers

Extends [the exact odd mixed-moment test](https://github.com/eliottcassidy2000/math/commit/60ecb86067f572495a594f0b443bdd5a145a17ff) using the Atlas [hidden mixed direction](https://github.com/eliottcassidy2000/abstract-structures/blob/main/concepts/hidden-mixed-direction/README.md). Unlike the [one-newcomer transitive-core Prouhet delay](https://github.com/eliottcassidy2000/math/commit/ab8620f77427970622e6f0c05aeeb870aaa6ba4a), here each individual contact is blind in **every degree**, and the nonzero signal is genuinely joint.

## Explicit exact delay

For every even r≥0 set d_j=2^(j+1)−1 (0≤j<r), D=Σd_j, and use any odd carousel order n>D+1. Take x=e_0. There is a binary y with exactly 2^r ones such that the characteristic polynomial after adding both newcomers first distinguishes the carousel from its converse in reciprocal degree r+4. The absolute difference of the two coefficients there is ∏d_j. Either arc between the newcomers works.

Write n=2m+1 and label vertices mod n, with i beating i+1,...,i+m. Let Q be the operator (Qv)_i=v_(i+m+1) and S=A−Aᵀ. On Q^l, exponents l=2j give positive shifts j, and l=2j+1 give negative shifts m+1+j. Thus S=Σ_(l=1)^(n−1)(−1)^l Q^l=(I−Q)(I+Q)^−1, since Q^n=I and n is odd. Take
```
y=Y(Q)e_0,   Y(q)=q ∏(1+q^d_j).
```
The d_j are superincreasing, so the coefficients are binary; the support has no wrap. The moments xᵀS^k y read the coefficient of q^0 after reducing (1−q)^k Y(q)/(1+q)^k in Q[q]/(q^n−1), with coefficients over the rationals. For k≤r the denominator cancels: each odd d_j supplies a factor 1+q. The resulting polynomial has zero constant and degree D+1<n, so the moment is zero.

At k=r+1, write N(q)=(1−q)^(r+1)Y(q)/(1+q)^r. Then N(0)=0 and R=N(−1)=−2^(r+1)∏d_j. Division N=(1+q)H+R gives deg H=D+1<n and H(0)=−R. The inverse of 1+q in the quotient has constant 1/2, so the moment is −R/2=2^r∏d_j. The core is regular, so x and y are individually blind; the linked mixed-moment criterion now gives the coefficient result. Minimum orders in this explicit construction are 3,7,29,123,505 for r=0,2,4,6,8. These are not claimed to minimize the order among all witnesses.

## Polynomial-size existence bound

For every sufficiently large odd n there is also a binary contact with first distinguishing degree Ω(sqrt(n/log n)), not merely the explicit logarithmic scale above. Let m=(n−1)/2 and map every subset E⊆{1,...,m} to the r moments e_0ᵀ S^(2j+1) 1_E for 0≤j<r. The absolute row sum of S^k is at most (n−1)^k. Thus at most 3^r(n−1)^(r²) signatures are possible. If 2^m exceeds this, two different subsets E,F collide. For y take indicators of E without F on the positive half and the reflected indicators of F without E on the negative half. Reflection negates S and fixes e_0, so the r moments vanish. Its antisymmetric part is nonzero.

To see the collision is not silent forever, restrict to the m-dimensional antisymmetric space for reflection. The odd rows e_0ᵀS^(2j+1), 0≤j<m, span its dual. Indeed the Fourier modes with indices l and n−l pair; for 1≤l≤m the vector e_0 has nonzero projection on the cosine component and S takes it to a nonzero sine component. The eigenvalue of S on mode l is i[cos(πl/n)−(−1)^l]/sin(πl/n), from the finite sine sum. Its absolute value is cot(πl/2n)>1 for l odd and tan(πl/2n)<1 for l even; each branch is strictly monotonic. Hence the squared eigenvalues are distinct and the row span claim follows by Vandermonde. A first nonzero odd moment therefore exists and has index at least 2r+1, so the first spectral difference has degree at least 2r+4. For each fixed ε>0, r=floor((1−ε)sqrt(m/log₂(n−1))) satisfies the inequality for sufficiently large n. This part is existential.

## Exact replay

First verify the odd moments directly by sliding each half-circle sum, then compare the full characteristic polynomials in both arc orientations at n=3,7,29.
```js
const rows=[];
for(const r of [0,2,4,6,8]){
 let D=0,Y=[0],prod=1n;for(let j=0;j<r;j++){const d=2**(j+1)-1;D+=d;prod*=BigInt(d);Y=Y.concat(Y.map(t=>t+d));}let n=D+3,m=(n-1)/2;let v=Array(n).fill(0n);Y.forEach(t=>v[(n-((t+1)*(m+1))%n)%n]=1n);
 const moments=[];for(let k=1;k<=r+1;k++){let w=0n;for(let j=1;j<=m;j++)w+=v[j]-v[n-j];let q=[w];for(let i=0;i<n-1;i++)q.push(q[i]-v[i+1]-v[i]+2n*v[(i+m+1)%n]);v=q;if(k%2)moments.push(v[0]);}
 if(moments.slice(0,-1).some(x=>x!==0n)||moments.at(-1)!==2n**BigInt(r)*prod)throw Error(JSON.stringify([r,n,moments.map(String),String(prod)]));
 rows.push([r,n,moments.map(String),String(prod)]);}
text(rows);

function adj(A){
 const n=A.length;let B=Array.from({length:n},(_,i)=>Array.from({length:n},(_,j)=>BigInt(i===j))),out=[1n];
 for(let k=1;k<=n;k++){
  const C=A.map(row=>row.map((_,j)=>row.reduce((s,a,i)=>s+a*B[i][j],0n)));
  const c=-C.reduce((a,row,i)=>a+row[i],0n)/BigInt(k);
  out.push(c);C.forEach((row,i)=>row[i]+=c);B=C;
 }return out;
}
for(const r of [0,2,4]){
 let Y=[1],P=1n;for(let j=0;j<r;j++){let d=2**(j+1)-1;P*=BigInt(d);Y=Y.concat(Y.map(t=>t+d));}
 const n=Math.max(...Y)+2,m=(n-1)/2;
 const x=Array.from({length:n},(_,i)=>BigInt(i===0)),y=Array(n).fill(0n);
 for(const t of Y)y[(n-(t*(m+1))%n)%n]=1n;
 const A=Array.from({length:n},(_,i)=>Array.from({length:n},(_,j)=>BigInt(i!==j&&(j-i+n)%n<=m)));
 const T=A.map((a,i)=>a.map((_,j)=>A[j][i]));
 for(const eta of [0n,1n]){
  const f=B=>adj([...B.map((a,i)=>[...a,1n-x[i],1n-y[i]]),[...x,0n,eta],[...y,1n-eta,0n]]);
  const u=f(A),v=f(T),k=u.findIndex((a,i)=>a!==v[i]);
  if(k!==r+4||u[k]-v[k]!==-(2n*eta-1n)*P)throw Error("spectral mismatch");
 }
}

```
