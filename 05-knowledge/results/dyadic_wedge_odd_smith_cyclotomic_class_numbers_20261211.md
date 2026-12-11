# Odd Smith factors of the dyadic wedge come from cyclotomic minus class numbers

**Proved.** In the full raw dyadic half-size wedge (nonunits and negative tie retained) at modulus \(2^k\), the prime-to-two Smith factors are governed by \(L(0,\chi)\) for primitive odd characters of the dyadic conductors. In particular the exceptional odd primes are exactly the odd prime divisors of the relative class number \(h^-(\mathbb Q(\zeta_{2^k}))\). The earlier odd-character rank calculation now gains all odd-prime elementary divisors, not just the count of rank losses.

For \(p\ge3\) put \(h_p=2^{p-3}\), \(F_p(X)=\sum_{i<h_p}\operatorname{sgn}_{2^p}(5^i)X^i\), where the half sign is \(+1\) on the lower half of odd residues and \(-1\) on the upper half. Set \(K_p=\mathbb Q(\zeta_{2^p})\). At an odd rational prime \(\ell\), use all prime ideals \(\mathfrak l\) above \(\ell\) in the character-value field \(\mathbb Q(\zeta_{2h_p})\), and \(f_p=\operatorname{ord}_{2h_p}(\ell)\). For each positive valuation
\[
           e=v_{\mathfrak l}\!\left(F_p(\zeta_{2h_p})\right)
\]
the full wedge has \(f_p(k-p+1)\) elementary divisors \(\ell^e\), adding multiplicities over \(3\le p\le k\) and all these prime ideals. This statement concerns odd torsion only; the binary rank is a separate result, not the \(\ell=2\) substitution.

## Identify the spectral polynomial exactly

An odd primitive character \(\chi\) of conductor \(2^p\) has \(\chi(5)^{h_p}=-1\). The half translation \(a\mapsto a+2^{p-1}\) multiplies its character by \(-1\). Pairing across the two halves in the generalized Bernoulli sum gives
\[
 L(0,\chi)=-\frac1{2^p}\sum_{a=1}^{2^p}a\chi(a)
           =\frac12\sum_{0<a<2^{p-1}}\chi(a)=F_p(\chi(5)).
\]
For the last equality, write the odd units in groups of four \(\pm5^i,\ \pm5^{i+h_p}\), \(i<h_p\). The two lower-half characters in each group both equal \(\operatorname{sgn}_{2^p}(5^i)\chi(5)^i\). The values \(F_p\) are therefore a single Galois orbit over the character-value field, with all its embeddings counted.

The cyclotomic [relative class number formula](https://pari.math.u-bordeaux.fr/dochtml/html/Galois_theory_and_class_field_theory.html) reads \(h^-(K)=Q(K)w(K)\prod_{\chi\ \mathrm{odd}}L(0,\chi)/2\), with the division by two in each factor. The unit index here is one: if a unit-to-conjugate ratio were an odd power of \(\zeta_{2^p}\), multiply the unit by a root of unity to make the ratio exactly \(\zeta_{2^p}\). Its quotient by \(1+\zeta_{2^p}\) would be real, but would have valuation \(-1\) at the unique prime over 2. This is impossible since the extension over the real subfield has ramification index 2 there. The ratio is a root of unity by Kronecker's theorem; an even power can be canceled by multiplying by a root of unity. Comparing consecutive conductors, the old odd characters have unchanged \(L\)-values, \(w(K_p)/w(K_{p-1})=2\), and there are \(h_p\) new primitive odd factors. Consequently
\[
        \operatorname{Res}(X^{h_p}+1,F_p)
              = 2^{h_p-1}\frac{h^-(K_p)}{h^-(K_{p-1})}.               \tag{1}
\]

## The shell-constant correction removes a unit, not odd torsion

Work over \(\mathbb Z_\ell\) for odd \(\ell\). Delete the zero label. Let \(S\) be the sign matrix on shells \(t+s\le k-2\), zero on the other blocks, and write \(2W=E-S\), with \(E\) constant on shell pairs (coefficient 2 at the tie). Each shell consists of representatives modulo sign in the odd units at its natural exponent. Lift a vector to an odd function on the units. Half the full Fourier sum equals the sum over the representatives; passing to full Fourier coordinates in an unramified splitting extension uses matrices of unit determinant, because all group orders are powers of two. For a character of conductor \(2^p\), the block from shell \(s\) vanishes unless \(t+s=k-p\). A larger conductor is killed by coset averaging and a smaller conductor by half translation. The surviving block maps to the inverse character with multiplier \(F_p(\chi(5))\) times a power of 2, by the same half-sum calculation. At \(p=2\) the multiplier is a unit. Thus \(S\)'s elementary divisor valuations are already the listed character valuations, each repeated in \(k-p+1\) shells.

For the passage from \(S\) to \(W\), write \(J_t\) for the all-one vector in the physical shell \(t\), zero off it, and \(J\) for their column matrix. Its lifted half sign has only top-conductor modes: the lower conductors vanish by translation across the half. Write \(E=J C J^\top\), where \(C=C^\top\) is the shell-constant coefficient matrix and \(C_{00}=1\). The label-one column of \(S\) is \(\sum_t J_t\). Split its input \(e_1\), in shell zero, by the conductor idempotents defined by differences of averaging projections. They are integral after inverting 2. If \(v_t\) is its component of conductor \(2^{k-t}\), then \(Sv_t=J_t\), by the conductor-pairing rule and the top support of the target shell. Form \(V=(v_t)\). Since every \(v_t\) lives in shell zero, \(J^\top V=V^\top S V\) vanishes except in its \((0,0)\) entry by symmetry. That entry is 1 since \(\sum v_t=e_1\). Thus \(V^\top S V=e_0e_0^\top\) in shell-index notation.

Let \(D_0=V C V^\top S\), \(u=V C e_0\), and \(\lambda=u^\top S\). We have \(D_0u=u\), \(\lambda(u)=1\), \(\lambda D_0=\lambda\), and \(D_0^2=u\lambda\). Therefore \(I-D_0\) vanishes on the direct line \(Ru\) and is an automorphism on \(\ker\lambda\), where \(D_0^2=0\). The map \(S\) splits on these coordinates as a unit map \(u\mapsto Su\) and a map \(\ker\lambda\to\ker u^\top\), because \(u^\top Su=1\). Finally \(2W=-S(I-D_0)\). It replaces that unit summand by a zero and preserves every nonunit elementary divisor. Restoring label zero merely adds a second zero. Unramified base change preserves valuation exponents, and conjugates attached to a prime ideal have its residue degree multiplicity. This proves the stated formula.

## Exact norm controls

The successive quotients in (1) for \(p=3,\ldots,9\) are
\[
 1,\ 1,\ 1,\ 17,\ 21121,\ 29102880226241,\
 599306027054017337136679953037180417 .
\]
For \(p=6,7,8\) the displayed quotients are primes (trial division suffices); each is \(1\bmod 2h_p\). Thus the first affected layer for each has precisely one odd elementary divisor of valuation one, and every higher wedge size repeats it \(k-p+1\) times from this conductor. Higher conductors can separately contribute at the same rational prime. This links the rank exceptions to exact Dirichlet values and class numbers, not to a GRH assertion.

Replay by taking the determinant of multiplication by \(F_p\) in \(\mathbb Z[X]/(X^{h_p}+1)\).

~~~js
function coeff(p){
 let modulus=2n**BigInt(p),h=2**(p-3),v=1n,out=[];
 for(let i=0;i<h;i++){out.push(v<modulus/2n?1n:-1n);v=5n*v%modulus;}
 return out;
}
function norm(F){
 const n=F.length, A=Array.from({length:n},(_,i)=>Array.from({length:n},(_,j)=>i>=j?F[i-j]:-F[i-j+n]));
 let q=1n,sgn=1n;
 for(let i=0;i<n-1;i++){
  let j=i;while(j<n&&!A[j][i])j++;
  if(j===n)return 0n;
  if(j!==i){[A[j],A[i]]=[A[i],A[j]];sgn=-sgn;}
  const pivot=A[i][i];
  for(let s=i+1;s<n;s++)for(let t=i+1;t<n;t++){
   let z=A[s][t]*pivot-A[s][i]*A[i][t];
   if(z%q)throw Error("division");
   A[s][t]=z/q;
  }
  q=pivot;
 }
 return A[n-1][n-1]*sgn;
}
let got=[];
for(let p=3;p<=9;p++){let F=coeff(p),N=norm(F),power=2n**BigInt(F.length-1);
 if(N%power)throw Error("power");
 got.push((N/power).toString());}
if(got.join(",")!=="1,1,1,17,21121,29102880226241,599306027054017337136679953037180417")
 throw Error("resultants");
~~~
