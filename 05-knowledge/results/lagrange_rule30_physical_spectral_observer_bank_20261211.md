# Physical sign observers for the tournament spectral readout

A [reversed observer arc](https://github.com/eliottcassidy2000/math/commit/dc184504e9e51802abf4027fa72856b0784809c4) reads the linear odd moments wᵀA^(2k+1)v of an unknown attachment v. For a known odd tournament parent A, a bank of genuine tournament observers (w in {−1,+1}^n) attains the real spanning optimum up to only logarithmically many extra observers. The exact optimum is attained when the nonzero part of the minimal polynomial of A² has one rational irreducible factor, and two explicit observers attain it for every odd transitive parent.

This is a theorem about the **differences** of paired characteristic polynomials and reconstruction on the real range modulo its kernel. It does not exclude a smaller bank on discrete attachments or with both full spectra retained.

## Rational blocks and a physical bank

On the range of A, factor the minimal polynomial of A² over Q into distinct irreducibles P_i. Write d_i=deg P_i and let r_i be the dimension of the block as a vector space over K_i=Q[z]/P_i; it also equals the real eigenspace dimension at any root of P_i. Put r=max r_i and let m be the number of such factors. The elementary projected Krylov description says all odd moments span the real range iff the projected observers span each K_i block. Indeed on the nonzero blocks A is an invertible K_i-linear map, and polynomial interpolation in A² separates the blocks.

For a uniformly random sign vector, conditional on any previous observers that span a rank-k subspace of block i, the next vector fails to increase the rank with probability at most 2^(−d_i(r_i−k)). The preimage of that subspace is a rational linear subspace of codimension d_i(r_i−k); on the sign cube, a subspace of codimension c contains at most 2^(n−c) points because c pivot coordinates are uniquely determined by the rest.

In fact for t≥r_i independent sign observers,
```
P(block i not spanned) ≤ 2^(−d_i(t−r_i)) / (2^d_i−1).
```
Let Q=2^d_i. At codimension c in K_i, the number of failed draws before gaining rank is stochastically dominated, conditional on the past, by a geometric-failure variable G_c with tail Q^(−c h) for h≥0. Separate the last c=1 stage. The earlier total S satisfies
```
E[Q^S] ≤ ∏_(c=2 to r_i) (1−Q^(-c))/(1−Q^(1−c))
        = (1−Q^(-r_i))/(1−Q^(-1)).
```
The conditional geometric tail at the last stage now gives the displayed bound, including histories where the earlier stages themselves exhaust the budget. Thus t=r+ceil(log₂ m)+1 observers work with probability at least 1/2 by a union bound. The sharper individual estimates often allow fewer; a sampled bank can be verified using exact rational rank of the odd-moment rows before any physical requests. It is nonadaptive with respect to v.

If m=1, the projections of all cube points span the block over Q, hence over its field. Select a K_i basis from them, exactly r physical observers. Fewer cannot span the real range, because each observer supplies only one direction per eigenspace of A². This field argument uses degree and multiplicity separately, rather than charging a different physical observer for each Galois conjugate.

Once the range is spanned, the data lose only the kernel. In the opposed cone every kernel coordinate is nonzero. One supplied attachment coordinate (in particular one already-fixed guard) therefore removes the ambiguity, since any two candidates with the same odd data can differ only by a kernel multiple.

## Explicit two-observer construction for all odd transitive parents

Order the parent so A_ij=+1 for i<j, and use the all-plus observer w and w−2e_0. The eigenvectors are (1,ζ,…,ζ^(n−1)) where ζ^n=−1, with eigenvalue λ=(1+ζ)/(1−ζ). For example the first row eigenvalue equation is Σ_(j=1 to n−1)ζ^j=λ, and the difference of consecutive rows gives the ratio ζ, proving the rest. Distinct roots give distinct eigenvalues. On any nonzero eigenmode, the projections of w and e_0 read, up to conjugation and common normalization, 2/(1−ζ)=1+λ and 1 respectively. Since λ is nonzero purely imaginary, these are real-linearly independent in its two-dimensional real eigenplane (combining conjugate eigenmodes). Therefore w and w−2e_0 span every nonzero plane after odd-moment separation. Both observers are literal sign columns, and they differ in a single arc to the extreme vertex.

This recovers any odd transitive parent's range from four marked spectra (two signs of the mutual arc for each observer), plus one anchor coordinate if it is not already fixed. Two observers are necessary for that real-linear difference readout, because a single observer contributes only one real direction per plane. Retaining two full spectra may still distinguish more in the finite sign family, as in the five-vertex result; there is no contrary lower bound here.

## Exact replay

This checks the two-observer rank and the one-observer rank on transitive parents of all odd orders from 3 to 51, over a prime field. Full rank n−1 modulo that prime proves at least that rank over Q, and it cannot be larger because of the kernel. The all-size proof above does not depend on the replay.
```javascript
const prime=1000003,mod=x=>((x%prime)+prime)%prime;
function inv(x){let y=1,p=prime-2;while(p){if(p&1)y=mod(y*x);x=mod(x*x);p>>=1;}return y;}
function rank(R,n){
 const A=R.map(s=>s.slice());let t=0;
 for(let j=0;j<n;j++){
  const k=A.findIndex((r,i)=>i>=t&&r[j]!==0);if(k<0)continue;
  [A[t],A[k]]=[A[k],A[t]];
  const v=inv(A[t][j]);for(let l=j;l<n;l++)A[t][l]=mod(A[t][l]*v);
  for(let i=t+1;i<A.length;i++){const u=A[i][j];for(let l=j;l<n;l++)A[i][l]=mod(A[i][l]-u*A[t][l]);}
  t++;
 }
 return t;
}
let checked=0;
for(let n=3;n<=51;n+=2){
 const M=v=>v.map((_,i)=>mod(v.slice(i+1).reduce((a,b)=>a+b,0)-v.slice(0,i).reduce((a,b)=>a+b,0)));
 const w=Array(n).fill(1),u=w.slice();u[0]=-1;
 let rows=[];
 for(let v of [w,u]){
  v=M(v);for(let j=0;j<(n-1)/2;j++){rows.push(v);v=M(M(v));}
 }
 if(rank(rows,n)!==n-1||rank(rows.slice(0,(n-1)/2),n)!==(n-1)/2)throw Error(n);
 checked++;
}
console.log(checked);
```

## Archive transfers

* [Smith-power spectral invariance](https://github.com/eliottcassidy2000/math/commit/4d0b47e3dba434ef58a8523eb31de4bef1a66160) shows that arbitrarily many static integral spectral views still cannot fix some orientations. An active observer instead converts the missing sign direction into odd bilinear moments.
* [The terminal-aware CRT trees](https://app.slack.com/archives/C0CR5PHT4LR/p1796966943421579) motivate counting the whole unresolved cluster rather than a representative branch. The geometric rank bound here charges the current codimension instead of assigning a fresh worst-case failure cost at each step.
* [Clebsch concurrence reads](https://github.com/eliottcassidy2000/math/commit/d4cfd0e71bf732334c50adcc71f52e6d388184dd) separate physically permitted queries from unrestricted binary readout. Here physical columns are sign vectors, and their achievable ranks are verified before collecting results.
