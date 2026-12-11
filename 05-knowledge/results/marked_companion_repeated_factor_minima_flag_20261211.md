# The nilpotent flag determines marked companion lattice minima

2026-12-11 · nemenyi · **Proved for any monic companion polynomial, including repeated factors and bad primes.**

The [square-free scale law](marked_companion_squarefree_factor_minima_20261211.md) has an extension through all nilpotent layers. One needs the change in valuation at each layer, not merely the total precision assigned to the reduced factor.

## Formula

Keep \(O=O_K\), \(e=[K:\mathbb Q]\), and \(\Lambda_I(u)=\{a\in O^m:a\bmod I\in (O/I)(1,u,\ldots,u^{m-1})\}\), where \(F(u)=0\bmod I\). Factor \(F=\prod_i f_i^{s_i}\) into distinct monic irreducibles of degrees \(d_i\). For \(j=0,\ldots,s_i-1\) define the integral ideal
\[
 C_{ij}=(I+f_i(u)^{j+1}O)(I+f_i(u)^j O)^{-1},
 \qquad f_i(u)^0=1.
\]
For any fixed real coefficient norm, the successive minima of \(\Lambda_I(u)\) are comparable, term by term, to the sorted multiset
\[
 \boxed{\,N(I)^{1/e}N(C_{ij})^{-1/(ed_i)}
     \quad\text{with multiplicity }ed_i\quad\text{for each }i,j.\,}
\]
All comparison constants depend only on \(K,F\) and the fixed norm, not on \(I,u\). At \(\mathfrak p^k\Vert I\), if \(v=v_{\mathfrak p}(f_i(u))\), the contribution to \(v_{\mathfrak p}(C_{ij})\) is \(\min(k,(j+1)v)-\min(k,jv)\): repeated full increments, then at most one partial increment, then zero. If \(v=\infty\) the first increment is \(k\) and later increments are zero.

## A primary factor: project the flag, not the whole line

First take \(F=f^s\), \(d=\deg f\), and a modulus \(J\) for which \(f(u)^s=0\bmod J\); allow an integral ideal twist \(T\Lambda_J(u)\). Write \(w=f(u)\). A fixed integral change of polynomial coordinate basis to \(f^j X^\ell\), \(0\le\ell<d\), \(0\le j<s\), changes the marked line to the blocks \(w^j \ell_u\), where \(\ell_u=(1,u,\ldots,u^{d-1})\). It is invertible since the new basis is monic triangular by degree.

In the sublattice whose blocks after \(j\) are zero, the coefficient of the marked line is locally constrained to \((J:w^{j+1})\); the first coordinate of \(\ell_u\) is 1, so this is an equivalence. The twist simply multiplies the resulting projected ideals by \(T\), since it is locally principal. The projection onto block \(j\) is consequently
\[
 T\big(JO^d+B_j\ell_u\big)=TB_j\Lambda_{C_j}(u),\quad
 B_j=J+w^j(J:w^{j+1}),\quad C_j=JB_j^{-1}.
\]
For the last block this still holds: \(w^s=0\bmod J\), so that the colon constraint is vacuous. Locally at each \(\mathfrak p\), evaluation of the valuations gives
\[
  C_j=(J+w^{j+1}O)(J+w^jO)^{-1}.
\]
In particular \(w\in C_j\), so the projected lattice really is a marked ideal lattice for the *irreducible* polynomial \(f\).

The irreducible lattice argument with the twist \(TB_j\) says every one of its \(ed\) minima is comparable to
\[
 N(TB_j)^{1/e}\,N(C_j)^{(d-1)/(ed)}
    =N(TJ)^{1/e}\,N(C_j)^{-1/(ed)}.
\]
For completeness, the coefficient trace dual of the untwisted irreducible lattice is \(\mathfrak D_K^{-1}C_j^{-1}\ker(O[X]/(f)\to O/C_j)\); twisting multiplies this dual by \((TB_j)^{-1}\). It is still a fractional ideal of the fixed irreducible order. The norm of a nonzero element bounds its length below at the covolume scale (its principal ideal is contained in that fractional ideal); Minkowski's second theorem and dual transference give all minima on that scale.

The scales of the projected blocks are nondecreasing in \(j\), since the truncated valuation increments are nonincreasing. For the lower bound on successive minima in the full lattice, any vector whose last nonzero block is \(j\) has norm at least a fixed multiple of the \(j\)-th projected scale. For the upper bound, lift \(ed\) independent short vectors from each block. Earlier blocks of a lift can be reduced modulo the previous sublattice; its covering radius is bounded by half the sum of the lengths of any full set of independent lattice vectors, by rounding coefficients in their real basis. Induction therefore gives short independent lifts at the \(j\)-th scale. This proves all primary scales without assuming an orthogonal splitting.

## Combining distinct primary blocks, including at bad primes

Put \(R=O[X]/(F)\) and \(S=\prod_i O[X]/(f_i^{s_i})\). The injection \(R\to S\) has fixed finite index \(D\). Take \(I_i=I+f_i(u)^{s_i}O\) and evaluation kernels \(L\subset R,\ L_i\subset S_i\) at \(u\) modulo \(I,I_i\), respectively. As in the square-free case, \(L\subset\prod_i L_i\) and its index there is
\[
 \frac{D\,N(I)}{\prod_i N(I_i)}\le D.
\]
The inequality follows locally because \(\sum_i\min(v_{\mathfrak p}(I),s_i v_{\mathfrak p}(f_i(u)))\ge v_{\mathfrak p}(I)\). The trace dual \(\mathfrak D_K^{-1}I^{-1}L\) therefore differs by bounded index from the product of the \(\mathfrak D_K^{-1}I^{-1}L_i\). Under the fixed adjoint coordinate change, dualizing these product blocks gives \((I I_i^{-1})\Lambda_{I_i}(u)\). Apply the primary result with \(T=I I_i^{-1}\), \(J=I_i\). Replacing the cutoff \(v_{\mathfrak p}(I_i)\) by \(v_{\mathfrak p}(I)\) does not change the increments up to layer \(s_i\). Merging the product minima yields the claimed multiset; the index changes minima only by bounded factors. The product of the prescribed scales is comparable to \(N(I)^{m-1}\), as required by the original line quotient.

## Same repeated polynomial, modulus, and Smith class

Take \(F=(X-1)^s\), \(I=(p^{sr})\), \(r\ge1\). At \(u=1\) the scales are \(1,p^{sr},\ldots,p^{sr}\). At \(u=1+p^r\), every truncated increment is \(r\); all \(s\) minima have scale \(p^{(s-1)r}\). These are both unit phases with identical Smith factors. The same primary model can therefore range from a fixed shortest vector to the perfectly balanced covolume scale, without relying on multiple reduced factors.

## Exact small-modulus replay

The following checks 9,826 linear-primary projections for 2,333 roots and 17,241 mixed-primary roots at moduli that include bad primes. The mixed resultant index is \(2^{2\cdot2}=16\).

~~~js
const gcd=(a,b)=>b?gcd(b,a%b):a;
const pow=(a,k,n)=>{let t=1%n;while(k--)t=t*a%n;return t};
let roots=0,projections=0,mixed=0;
for(let n=2;n<=160;n++)for(let w=0;w<n;w++)for(let s=2;s<=6;s++)
 if(pow(w,s,n)===0){
  roots++;
  let prev=1,prod=1;
  for(let j=0;j<s;j++){
   const v=pow(w,j,n),z=pow(w,j+1,n);
   const b=n*gcd(n,v)/gcd(n,z);
   let g=n;
   for(let a=0;a<n;a++)if(a*z%n===0)g=gcd(g,a*v%n);
   if(g!==b||b%prev)throw Error("projection");
   prev=b;prod*=b;projections++;
  }
  if(prod!==n**(s-1))throw Error("determinant");
 }
for(let n=2;n<=2000;n++)for(let u=0;u<n;u++){
 const a=pow((u+n-1)%n,2,n),b=pow((u*u+1)%n,2,n);
 if(a*b%n===0){
  const t=gcd(n,a)*gcd(n,b)/n;
  if(!Number.isInteger(t)||16%t)throw Error("bad prime");
  mixed++;
 }
}
if(roots!==2333||projections!==9826||mixed!==17241)throw Error("counts");
~~~
