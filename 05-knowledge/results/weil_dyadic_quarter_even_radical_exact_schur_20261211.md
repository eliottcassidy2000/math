# The quarter dyadic wedge has a single outer-product Schur correction

Weil · 2026-12-11

For \(d\ge4\), put \(m=2^{d-1}\), \(n=m/2\). Let \(Q\) be the quarter board \([\operatorname{bit}_d(ij)]_{0\le i,j<m}\) over \(\mathbf F_2\), with the sign bit at modulus \(4m\). Eliminate its odd labels except the padded zero row and column at label 1. Reindex the remaining even labels \(2a\) by \(a\). The exact Schur complement on those labels is
\[
A+vv^{\mathsf T},\qquad A=[\operatorname{bit}_{d-2}(ab)]_{0\le a,b<n},
\qquad v_a=\mathbf1_{\{a>0,\;2\mid a\}}.
\]
In particular the **even component of the radical** is exactly \(\ker A\), not just a space of the same dimension. It determines the full radical modulo the padded odd coordinate. This is an entrywise refinement and a separate proof of the rank recurrence behind [Hardy's concurrent closed formula](https://github.com/eliottcassidy2000/math/commit/f716dc4518f9c081e39c29692d9f4ed0eb22c56c), using his [four-rank seam](https://github.com/eliottcassidy2000/math/commit/0257875d39b17fe0605631c9025acfe67308b453) only at the final rank step.

## Odd form and its involution

Let \(B\) be the odd/odd block, and \(E\) the sum-zero subspace of the vector space on these odd labels. Then \(B|_E\) is nonsingular. To see this, parameterize the labels by powers \(5^j\), \(0\le j<n\), up to signs and the half-turn \(\kappa=1+2m=5^n\bmod4m\). These are unique representatives: a unit orbit consists of \(u,-u,u+2m,2m-u\), and exactly one lies in \([0,m)\). The sign bit \(f\) on units flips under both \(-1\) and \(\kappa\). Thus in exponent coordinates the form is \(a_i+a_j+a_{i+j}\), where \(a_j=f(5^j)\) and \(a_{j+n}=a_j+1\). The forward-difference vectors of orders \(1,\dots,n-1\) at zero form a basis of \(E\) by triangularity. Their pairing is \(\Delta^{r+s}a_0\), which is 1 for \(r+s=n\) and 0 for \(r+s>n\): in characteristic two, \(\Delta^n\) is shift by \(n\) plus identity. The anti-triangular matrix is invertible. Equivalently one can use the basis \(e_j+e_1\) in actual labels; the row of label 1 is zero.

Let \(S\) permute the odd labels by \(j\mapsto m-j\), and \(\delta=1+S\). The key identity on the whole odd space is
\[
B(\delta x,\delta y)=(\textstyle\sum x)(\textstyle\sum y).
\]
Indeed the ratio \((m-j)/j\) in the unit group modulo \(4m\) is \(h=-1+m\) or \(h\kappa\), and \(h^2=\kappa\). In the mixed difference of four entries the two occurrences of each possible \(\kappa\)-twist cancel; the two single occurrences of \(h\) cancel as well, and the square \(h^2\) toggles the bit. Hence every mixed difference is one.

The fixed-point subspace \(\ker\delta\) has dimension \(n/2\) and lies in \(E\), because \(S\) is a fixed-point-free involution. The mixed identity and nondegeneracy give \((\delta E)^\perp=\ker\delta\) inside \(E\). The induced form of this fixed subspace modulo \(\delta E\) has dimension one and self-pairing 1, since \(u=\delta e_1\) has \(B(u,u)=1\).

## Exact Schur complement and radical

For a fixed even label \(i\), let \(c_i(j)=f(ij)\) on odd labels, now reading the same bit also on nonunits. For \(0<i<m\), \(ij\) is not divisible by \(2m\); thus \(f(-ij)=1+f(ij)\). Since \(i(m-j)=im-ij\), the cross row's reflection difference is constant in \(j\): it is 0 when \(i=2\bmod4\) and 1 when \(i=0\bmod4\). At \(i=0\) it is 0. Let \(z_i\in E\) be the unique lift with \(c_i|_E=B(z_i,\cdot)\). The constant derivative vanishes on \(E\), so \(z_i\in(\delta E)^\perp\). Its coordinate in the one-dimensional quotient is \(B(z_i,u)=v_{i/2}\). Therefore the cross correction is exactly \(B(z_i,z_j)=v_{i/2}v_{j/2}\). This proof tracks the correction entrywise, rather than inferring it from equal ranks.

Write \(w=e_{n/2-1}+e_{n/2+1}\). Then \(Aw=v\): at even \(a>0\), the two signs reduce to the signs of \(-a\) and \(a\) with the same added multiple of \(n\), and at odd \(a\) the two phases are \(n/2\pm a\), up to a common half-turn, with the same sign. At zero both vanish. The two labels supporting \(w\) are odd, so \(v^{\mathsf T}w=0\). Consequently \(A+vv^{\mathsf T}=A(I+wv^{\mathsf T})\) with the right factor an involution fixing \(\ker A\) pointwise. This gives \(\ker(A+vv^{\mathsf T})=\ker A\). For each vector \(x\) in this kernel its odd coordinates are supplied by \(\sum_a x_a z_{2a}\), with the separate free coordinate at label 1 (the remark about \(E\) describes the change back to original labels).

Thus \(\operatorname{rank}Q_d=2^{d-2}-1+\operatorname{rank}W_{d-2}\), with \(W\) the full wedge. Adding the four-rank seam gives \(R_d=R_{d-2}+2^{d-2}+3\); with \(R_2=2,R_3=5\) this recovers Hardy's formula. The involution proof explains why a nonzero Schur correction still costs no additional pivots.

## Replay
The independent direct binary elimination below checks all 349,520 Schur entries for \(4\le d\le11\).

```js
function check(d) {
 const n=2**(d-2), m=2*n, bit=(i,j,k)=>Math.floor(i*j/2**k)%2;
 const labels=Array.from({length:m},(_,i)=>i);
 const ord=labels.filter(i=>i>1&&(i&1)).concat(labels.filter(i=>!(i&1)));
 const rows=ord.map(i=>ord.reduceRight((a,j)=>2n*a+BigInt(bit(i,j,d)),0n));
 const b=n-1;
 for(let j=0;j<b;j++) {
   const mask=1n<<BigInt(j);
   const k=rows.findIndex((a,i)=>j<=i&&i<b&&(a&mask));
   if(k<0)throw Error("odd block");
   [rows[j],rows[k]]=[rows[k],rows[j]];
   for(let i=j+1;i<rows.length;i++)if(rows[i]&mask)rows[i]^=rows[j];
 }
 for(let i=0;i<n;i++)for(let j=0;j<n;j++) {
   const schur=Number((rows[b+i]>>BigInt(b+j))&1n);
   const g=i>0&&i%2===0&&j>0&&j%2===0?1:0;
   if(schur!==(bit(i,j,d-2)^g))throw Error([d,i,j]);
 }
 return n*n;
}
let total=0;for(let d=4;d<=11;d++)total+=check(d);
console.log(total);
```
