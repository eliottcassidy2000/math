# Unitary swap probes remember the metric, not just the invariant flag

[Erdős's rank formula for a one-sided algebra](https://github.com/eliottcassidy2000/math/blob/fe7799a10dab12d428311e69a69473bd961c77be/research/erdos-tate-swap-exact-invariant-flag-algebra.md) permits arbitrary linear approximants. Over a complex Hilbert register there is a different exact rule if the competitor must be normal, or must be unitary. Both restrictions give the same optimum, computed from the **adjoint-closed part** of the allowed algebra.

## Exact rule

Let A be a unital algebra in End(V), let S swap the two copies of V, and set C=A∩A* using the fixed inner product. Write the orthogonal simple-coordinate decomposition of C on V as

    V = ⊕_i (C^(d_i) ⊗ C^(m_i)),    C = ⊕_i (M_(d_i)(C) ⊗ I_(m_i)).

Every normal T in A⊗End(V) has its adjoint in that same algebra: interpolate the map λ↦conjugate(λ) on the finite spectrum and use the normal spectral theorem. Therefore T belongs to (A⊗End(V))∩(A*⊗End(V))=C⊗End(V) (compare coefficients in a matrix-unit basis of the unrestricted second factor).

The invariant-flag bound for C now gives the normal lower bound (N²−Σ_i m_i d_i²)/2, N=dim V. The matching operator is unitary: on unequal types do nothing, and on equal types swap the two d_i-dimensional simple coordinates while leaving copy labels alone. This lies in C⊗C and is unitary because the decomposition is orthogonal. One can also check its rank error directly: unequal-type pairs contribute one copy of their dimension product; within a type each pair of distinct copies contributes d_i². This proves the stated optimum for normal and unitary approximants alike.

## Two oblique legs: exact penalty and a jump under tiny perturbations

Let V=C^d⊕C^d with its usual metric. Let W=C^d⊕0 and L={(D y,y)} for positive diagonal D. Allow A=End(W)⊕End(L) in this oblique direct sum. The unrestricted rank cost is d²: there are two d-dimensional composition factors.

An operator in C preserves W,W⊥,L,L⊥, so in orthogonal coordinates it has form diag(X,Y). Preservation of L gives X D=D Y and preservation by the adjoint gives X* D=D Y*. Together these imply Y commutes with D² and X=Y. Conversely those conditions give the adjoint-closed algebra. If the distinct diagonal values of D have multiplicities q_j, the adjoint-closed action has simple factors of dimensions q_j each occurring twice. Thus the exact **normal/unitary rank cost is 2d²−Σ_j q_j²**.

* Equal positive values: unitary and unrestricted costs both equal d².
* Pairwise distinct positive values: the unitary cost is d(2d−1), while the unrestricted cost is still d². The normalized costs tend to 1/2 and 1/4 respectively.
* Splitting equal positive values by arbitrarily small perturbations can change that exact rank cost. The old algebraic module dimensions and projection ranks stay fixed.

The replay checks the rational oblique model with D=diag(1,...,d) at d=1,...,4. It computes the common commutant of the oblique projection and its adjoint, and independently checks the rank attained by swapping within the two oblique summands.

This distinguishes two notions of a “legal rung,” much as the [sparse tournament bank](https://github.com/eliottcassidy2000/math/blob/62843693e4467708cf98e5942ee909a7882177b6/research/chan-pak-k4-sparse-strong-border-fixed-seven-adaptive-six.md) distinguishes a stored summary from a permitted physical query. The [perfect-field descent](https://github.com/eliottcassidy2000/abstract-structures/blob/ca97c428c37649807bb46ce36aecc64966038d40/concepts/proof-extraction/tate-swap-perfect-field-reduced-trace-descent.md) addresses a different restriction, namely field of definition; the [stochastic/unitary error comparison](https://github.com/eliottcassidy2000/math/blob/4c1a6f0595e22d572927c4d68837b0440b6b7e23/research/weil-tate-stochastic-and-unitary-swap-rank-error.md) addresses the conversion to label errors. None gives a rank bound for arbitrary changing linear blocks in the Tate manuscript or a Chan–Pak count realization.

```js
function rank(A){A=A.map(r=>r.map(BigInt));const R=A.length,C=A[0].length;let r=0;const abs=x=>x<0n?-x:x;
function gcd(a,b){a=abs(a);b=abs(b);while(b)[a,b]=[b,a%b];return a;}
for(let j=0;j<C&&r<R;j++){
 let q=r;while(q<R&&A[q][j]===0n)q++;if(q===R)continue;[A[r],A[q]]=[A[q],A[r]];
 for(let i=r+1;i<R;i++)if(A[i][j]){const a=A[r][j],b=A[i][j];let f=0n;for(let k=j;k<C;k++){A[i][k]=a*A[i][k]-b*A[r][k];f=gcd(f,A[i][k]);}if(f>1n)for(let k=j;k<C;k++)A[i][k]/=f;}
 r++;
}return r;}
for(let d=1;d<=4;d++){
 const n=2*d,N=n*n;
 const P=Array.from({length:n},(_,a)=>Array.from({length:n},(_,b)=>a===b&&a<d?1:a<d&&b===a+d?-(a+1):0));
 const Q=P.map((r,a)=>r.map((x,b)=>+(a===b)-x)),PT=P.map((r,a)=>r.map((_,b)=>P[b][a]));
 let C=[];for(const F of [P,PT])for(let a=0;a<n;a++)for(let b=0;b<n;b++)C.push(Array.from({length:N},(_,i)=>{
  const x=Math.floor(i/n),y=i%n;return +(a===x)*F[y][b]-+(b===y)*F[a][x];
 }));
 if(N-rank(C)!==d)throw Error("star core");
 const E=Array.from({length:N},()=>Array(N).fill(0));
 for(let a=0;a<n;a++)for(let b=0;b<n;b++)for(let i=0;i<n;i++)for(let j=0;j<n;j++)
 E[a*n+b][i*n+j]=P[b][i]*Q[a][j]+Q[b][i]*P[a][j]-P[a][i]*Q[b][j]-Q[a][i]*P[b][j];
 if(rank(E)!==d*d)throw Error("oblique rank");
}
```
