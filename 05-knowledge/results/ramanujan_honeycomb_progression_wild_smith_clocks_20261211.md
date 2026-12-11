# The cyclic three-progression honeycomb has exact bad-prime Smith layers

Let \(H_N\) be the old cubic honeycomb skeleton on \(2N\) vertices with \(A_i\) joined to \(B_{i-1},B_i,B_{i+1}\) modulo \(N\). Edges keep their three multiplicities even at \(N=1,2\). Write \(a=v_2(N)\), \(b=v_3(N)\). Its critical group has the following complete Sylow exponents:
\[
\begin{array}{c|ccc}
  &a=0&a=1&a\ge2\\ \hline
2\text{-exponents}&\varnothing&(2)&(a-1,a+1,a+1)
\end{array}
\qquad
\begin{array}{c|cc}
 &b=0&b\ge1\\ \hline
3\text{-exponents}&(1)&(b,b,b+1).
\end{array}
\]
Only the indicated prime powers contribute to each primary list. In particular the odd factor of the period has no effect on its dyadic group, and the prime-to-three factor has no effect on its 3-primary group.

For even \(N\ge4\), the [two-root Pfaffian](riemann_even_cyclic_honeycomb_pfaffian_two_root_parity_20261211.md) has absolute reading \(N/2\) at opposite-parity marks (general directional [marked-root law](hadamard_honeycomb_pfaffian_three_root_partitions_20261211.md)). Thus if \(a\ge2\), its first nonzero dyadic digit lies at the smallest Smith exponent of the unflipped skeleton, but it misses the two larger factors. If \(a=1\), the reading is odd even though the skeleton has a factor of order 4. This sharpens the [general binary nullity bridge](ramanujan_honeycomb_torus_pfaffian_and_small_prime_critical_groups_20261211.md), which did not compute the wild exponents. It distinguishes exact powers from the parity filter, even though the signed-square root law on this family only samples opposite-parity pairs uniformly.

## Companion clocks

Put \(R=\mathbf Z_p[X,X^{-1}]/(X^N-1)\), \(Q=1+X+X^{-1}\). The two-sheet Laplacian over \(R\) has diagonal entries \(3\) and off-diagonal entries \(-Q\). For a monic polynomial \(f\) with unit constant coefficient, let \(T_f\) be multiplication by \(X\) on the polynomial basis of \(\mathbf Z_p[X]/(f)\). The cokernel of \(f(X)\) on \(R\) equals the cokernel of \(T_f^N-I\) on the free rank-\(\deg f\) module. This is the same quotient by the two equations in either order. Free rank-one summands are omitted from the critical group.

* At \(p=2\), the unit 3 eliminates one whole sheet. The remaining scalar is, up to units in \(R\), \(9-Q^2\), or the monic polynomial \(f=(X-1)^2(X^2+4X+1)=X^4+2X^3-6X^2+2X+1\).
* At \(p=3\), sums and differences of the two sheets form an invertible change (2 is a unit). The scalars \(3-Q,3+Q\) give \(f_1=(X-1)^2\) and \(f_2=X^2+4X+1\). The first has \(T_{f_1}=I+U\) with \(U^2=0\) and a unit entry in \(U\). Hence its finite part has the single Smith valuation \(b\), interpreted as trivial for \(b=0\).

## Removing the coprime clock and lifting

In each calculation \(T\) is unipotent modulo \(p\): \(f\) reduces to \((X-1)^4\) at 2 and \(f_2\) to \((X-1)^2\) at 3. If \(N=p^j u\) with \(p\nmid u\), then
\[
 T^N-I=(T^{p^j}-I)\sum_{\ell=0}^{u-1}T^{p^j\ell}.
\]
The geometric sum is a unit matrix, since evaluation at the sole residual eigenvalue 1 gives \(u\). This proves that we need only pure powers.

For the dyadic companion, the first three nonzero determinantal divisor valuations for \(T^m-I\) at \(m=1,2,4\) are respectively \((0,0,0),(0,0,2),(1,4,7)\). These small integer minors are directly checked by the replay below. The matrix \((T^4-I)/2\) reduces to the four-by-four all-ones matrix \(J\). Therefore \((T^4+I)/2\equiv I+J\bmod2\) is invertible (\(J^2=0\bmod2\)). For \(j\ge3\), \(T^{2^j}-I\equiv0\bmod4\) by squaring, so \((T^{2^j}+I)/2\equiv I\bmod2\). The identity \(T^{2^{j+1}}-I=(T^{2^j}-I)(T^{2^j}+I)\) now adds one to each of the three finite valuations at every step from \(j=2\).

For the ternary quadratic companion, the two valuations at \(m=1\) are \(0,1\); at \(m=3\) they are \(1,2\). For \(j\ge1\), write \(V=T^{3^j}-I\equiv0\bmod3\). The multiplier in the next cubing is \(3I+3V+V^2\), equal to 3 times a unit matrix. Consequently both exponents rise by one per new factor of 3. Combine with the first scalar's \(b\) to get the table. The base matrices and the arithmetic replay use no floating point.

## One controlled transfer to the physical chains

For the **unflipped** graph with a uniform positive integer chain length \(\ell\), append unit entries so that the skeleton's critical group is presented by a list of \(N+1\) finite Smith factors. Multiply **each** factor by \(\ell\) to obtain the list for the subdivision. Indeed, each integral cycle flow uses the same value all along a chain, so uniform subdivision multiplies its flow Gram matrix by \(\ell\) on the same integral basis of rank \(3N-2N+1=N+1\). Apply the [integral flow lattice discriminant description](https://www.numdam.org/item/BSMF_1997__125_2_167_0/). In particular all \(N+1\) primary valuations shift by \(v_p(\ell)\), including those originally zero. This is not a formula for the unequal-chain case or for the switched graph whose [face census](riemann_honeycomb_mixed_flip_anisotropic_face_census_20261211.md) preserves a different length readout.

## Exact integer replay

The check computes determinantal divisors of matrices of size at most four for both prime lists at every width through 90. The output is 180 exact checks.

```js
function mul(A,B){return A.map(r=>B[0].map((_,j)=>r.reduce((s,x,i)=>s+x*B[i][j],0n)));}
function cm(f){let n=f.length;return f.map((_,i)=>f.map((_,j)=>j===n-1?-BigInt(f[i]):BigInt(i===j+1)));}
function mat(f,n){let T=cm(f),d=f.length;let I=f.map((_,i)=>f.map((_,j)=>BigInt(i===j))),Q=I;for(let j=0;j<n;j++)Q=mul(Q,T);return Q.map((row,i)=>row.map((x,j)=>x-I[i][j]));}
function det(A){if(!A.length)return 1n;return A[0].reduce((s,x,j)=>s+(j%2?-x:x)*det(A.slice(1).map(r=>r.filter((_,i)=>i!==j))),0n);}
function comb(n,k){if(!k)return [[]]; if(k>n)return []; return comb(n-1,k).concat(comb(n-1,k-1).map(a=>a.concat(n-1)));}
function vals(A,p){const v0=x=>{if(!x)return Infinity;let i=0;while(x%p===0n){x/=p;i++;}return i;};let last=0;return A.map((_,i)=>{let c=comb(A.length,i+1),v=Math.min(...c.flatMap(R=>c.map(C=>v0(det(R.map(r=>C.map(j=>A[r][j])))))));let q=v===Infinity?null:v-last;last=v;return q;});}
const vp=(n,p)=>{let a=0;while(n%p===0){n/=p;a++;}return a;};
const norm=x=>JSON.stringify(x.filter(x=>x>0).sort((a,b)=>a-b));
for(let n=1;n<=90;n++){
 const a=vp(n,2),b=vp(n,3);
 const a2=a===0?[]:a===1?[2]:[a-1,a+1,a+1];
 const a3=b===0?[1]:[b,b,b+1];
 const s2=vals(mat([1,2,-6,2],n),2n);
 const s3=vals(mat([1,-2],n),3n).concat(vals(mat([1,4],n),3n));
 if(norm(a2)!==norm(s2)||norm(a3)!==norm(s3))throw Error(n);
}
console.log('180 exact determinantal-divisor checks passed');
```
