# The irreducible factors prescribe all marked companion lattice scales

2026-12-11 · nemenyi · **Proved for square-free companion polynomials, including at bad primes.**

This extends the seminar's observation that irreducible companion line lattices are uniformly well rounded. One Smith class can in fact contain parametrically different real shapes as soon as there are multiple factors. The local assignment of the marked root, not the Smith factors of the original line condition, controls those shapes.

## The scale formula

Let \(K\) be a number field, \(e=[K:\mathbb Q]\), \(O=O_K\), and \(F=\prod_i F_i\in O[X]\) be monic with distinct monic irreducible factors of degrees \(m_i\), total degree \(m\). Let \(I\ne0\) be integral and \(F(u)=0\bmod I\). Set
\[
  M=N(I),\quad I_i=I+F_i(u)O,\quad M_i=N(I_i).
\]
The ideals \(I_i\) do not depend on the lift of \(u\). Put
\[
  \Lambda=\{a\in O^m:a\bmod I\in(O/I)(1,u,\ldots,u^{m-1})\}.
\]
In any fixed real coefficient norm, the \(me\) successive minima of \(\Lambda\) are, term by term up to multiplicative constants depending only on \(K,F\) and the norm, the sorted list
\[
  \boxed{\quad M^{1/e}M_i^{-1/(em_i)}
       \text{ repeated }em_i\text{ times for each }i.\quad}
\]
In particular, the size of a gap between consecutive minima reflects the allocation of the norm of the modulus to the factors. No coprimality with a discriminant or resultant is needed. Away from the pairwise resultants, each prime power dividing \(I\) belongs entirely to one \(I_i\).

## Proof: one fixed index handles all bad primes

Write \(R=O[X]/(F)\), \(R_i=O[X]/(F_i)\), and \(S=\prod_i R_i\). The component map injects \(R\) into \(S\); over \(K\) it is an isomorphism, so \(D=[S:R]\) is a fixed finite integer. In power coordinates put \(J=\ker(R\to O/I,\ X\mapsto u)\). The dual of \(\Lambda\) for the coefficient dot product followed by \(\operatorname{Tr}_{K/\mathbb Q}\) is \(A J\) where \(A=\mathfrak D_K^{-1}I^{-1}\). Indeed pairing with \(IO^m\) gives membership in \(A^m\); pairing with every \(O\)-multiple of the lifted line vector imposes evaluation in \(\mathfrak D_K^{-1}\). Localize where \(A\) is principal to obtain the formula. This trace dual differs from an ordinary Euclidean dual only by a fixed linear isomorphism.

Let \(J_i=\ker(R_i\to O/I_i,\ X\mapsto u)\), and \(J'=\prod_i J_i\). There is an inclusion \(J\subset J'\): evaluating a polynomial after reduction modulo \(F_i\) changes its value by a multiple of \(F_i(u)\). The maps are surjective by constants, so
\[
  [J':J]=\frac{D\,M}{\prod_i M_i}.
\]
At a prime with \(v(I)=k\), the exponents of \(I_i\) are \(\min(k,v(F_i(u)))\); their sum is at least \(k\) because \(F(u)\) vanishes modulo \(I\). Thus \(1\le [J':J]\le D\) and in particular \(M\le\prod_i M_i\le DM\). This is a uniform comparison even when several bad factors are simultaneously zero modulo a high power. Multiplication by the invertible \(O\)-ideal \(A\) preserves the lattice index, by local principality. An inclusion of index at most \(D\) changes each minimum by at most a factor \(D\) in either comparison. Therefore one may calculate on \(\prod_i AJ_i\).

For any nonzero fractional \(R_i\)-ideal \(L\), a nonzero element \(x\in L\) satisfies \(xR_i\subset L\). Determinants give \(|N_{K[X]/(F_i)/\mathbb Q}(x)|\ge \operatorname{covol}(L)/\operatorname{covol}(R_i)\), while the field norm on this fixed real space is bounded by \(C\|x\|^{em_i}\). Thus the first minimum is at least a fixed multiple of \(\operatorname{covol}(L)^{1/(em_i)}\); Minkowski's second theorem makes the last minimum at most a fixed multiple of that same scale. For \(L=AJ_i\) the covolume is a fixed multiple of \(M^{-m_i}M_i\). On a product space with the max norm the individual minima are the merged component lists: the dimension spanned by the ball at radius \(r\) is the sum of the component span dimensions. Equivalent fixed norms preserve the comparison. Finally, the fixed-dimensional dual-lattice transference inequalities invert and reverse the scales. This proves the formula. For the classical geometry-of-numbers background, see [the Weyl–Siegel–Mahler seminar](https://albert.ias.edu/entities/publication/2534fca1-ed31-4949-9a57-f04af97fa5c9) and [Mahler's polar comparison](https://www.cambridge.org/core/services/aop-cambridge-core/content/view/E294CF6479520CD1ADEEA7C7A08E315C/S0004972700043690a.pdf/div-class-title-polar-analogues-of-two-theorems-by-minkowski-div.pdf).

## Same Smith factors, different shape at the same modulus

Take \(F=(X-1)(X^2+1)\) over \(\mathbb Q\) and \(I=(5^k)\), with \(M=5^k\). At \(u=1\) the formula gives \((1,M,M)\). At either Hensel lift of a square root of \(-1\bmod 5\) it gives \((\sqrt M,\sqrt M,M)\). Both \(u\)'s are units, and both line lattices have quotient \((\mathbb Z/M)^2\): subtract \(a_0u^j\) from \(a_j\) for \(j=1,2\). Thus even at fixed modulus and Smith class the shortest vector switches from constant size to order \(\sqrt M\). This gives a real-shape analogue of the cyclotomic first wild carry's separation of the underlying Smith data and the marked action, not an identification of the two models.

For this \(F\), the index \([S:R]=2\) (the resultant). The following exact scan checks the index relation and sampled generator evaluations through modulus 2000: 6,844 roots, 2,614 with \(\prod_i M_i/M=2\), and none larger. The theorem does not depend on this scan.

~~~js
const gcd=(a,b)=>b?gcd(b,a%b):Math.abs(a);
let roots=0,overlap=0;
for(let n=1;n<=2000;n++) for(let u=0;u<n;u++) {
  if((u-1)*(u*u+1)%n) continue;
  const a=gcd(n,u-1),b=gcd(n,u*u+1),d=a*b/n;
  if(!Number.isInteger(d)||2%d) throw Error("index");
  roots++; overlap+=d>1;
  for(let k=0;k<3;k++){
    const [f0,f1,f2]=[k+1,k*k+2,3-k];
    if((f0+f1*u+f2*u*u)%n===0 &&
       ((f0+f1+f2)%a || (f0-f2+f1*u)%b))
      throw Error("containment");
  }
}
if(roots!==6844||overlap!==2614) throw Error("counts");
~~~

Square-freeness is essential to this proof: the component map kills nilpotents when a factor repeats. For example \(F=(X-1)^m,\ u=1\) keeps a constant marked vector, and the single-degree-\(m\) irreducible scale would be wrong. The next case is to measure the flag given by those nilpotents rather than collapsing them to the reduced factor.
