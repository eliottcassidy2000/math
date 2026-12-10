# Five leading digits give a mod-eight quartic simplex obstruction
December 10, 2026. Following the [quadratic-character leading-digit test](https://app.slack.com/archives/C0CR5PHT4LR/p1796888278526529) and [the cubic case](https://app.slack.com/archives/C0CR5PHT4LR/p1796888389996199), the next case has a **quartic** local classification.

For every prime \(p\ge7\) and \(a\ge0\), let \(d=5p^a-1\). The exact additive basis order of the values of \(\binom{X}{d}\) on \(\mathbb Z_p\) is
\[
 \boxed{\ 2\ \text{if }p\equiv1\bmod8,\qquad 3\ \text{otherwise}.\ }
\]
Three occupied slots already suffice outside the exceptional leading prime for \(d=4\), by the [quartic value-set calculation](four_simplex_sharp_five_local_summands_and_leading_prime_gate_20261210.md); here the two-slot upper and lower bounds are exact.

## Transfer to the marked lower polynomial

Write \(P=p^a\). On \(X=Py-1\), the polynomial \(\binom{X}{5P-1}\) agrees **coefficientwise modulo \(p^2\)** with \(\binom{y-1}{4}\). Extract the factors with indices divisible by \(P\) in its product expression. The remaining product is \(\prod_{1\le u<5P,\ P\nmid u}(1-Py/u)\). Each nonconstant factor is divisible by \(p\), and its total linear coefficient vanishes modulo \(p^2\), because the indices \(u=p^{a-1}j\) with \(p\nmid j\) give five complete nonzero residue blocks mod \(p\). When \(a=0\) the product is empty. Any input outside that occupied branch has value zero mod \(p\) by Lucas, and zero is already among the occupied branch values.

Put \(x=2y-5\) and \(F(x)=(x^2-5)^2\), so \(384\binom{y-1}{4}=F(x)-16\). In the two-slot problem a target \(B\) corresponds to \(F(x)+F(z)=384B+32\). If a slot is outside the occupied branch, the corresponding \(F\)-value is 16 modulo \(p\). A regular value in the quartic fibre means at least one simple occupied input, which lifts to all target digits by the coefficientwise congruence. The one-slot image is at most \((p+1)/2\) and so never full.

## Two distinct singular-fibre obstructions

If \(p\equiv3\bmod4\), take the \(F\)-sum target 0. Two occupied inputs must have both squares zero mod \(p\); their actual \(F\)-sum remains zero mod \(p^2\). One occupied and one unoccupied input would require \(F=-16\), a nonsquare, and two unoccupied slots have \(F\)-sum 32. Thus a target with \(384B+32\equiv p\bmod p^2\) has no two-slot representation.

If \(p\equiv5\bmod8\), take \(F\)-sum target 25. Its curve factors over the quadratic extension as
\[
 (x^2+z^2-5+\sqrt2\,xz)(x^2+z^2-5-\sqrt2\,xz)=0.
\]
As \(2\) is nonsquare, a rational point lies on both factors, forcing \(xz=0\) and \(x^2+z^2=5\). These are all critical inputs and their sum stays 25 mod \(p^2\). A mixed occupied/unoccupied pair would need \(F=9\), hence \(x^2=2\) or \(8\), both nonsquares; two unoccupied slots give 32, not 25 for these primes. Thus \(384B+32\equiv25+p\bmod p^2\) is missed. Together with the three-regular-slot result these prove exactness in all three non-\(1\bmod8\) classes.

## Every two-slot fibre has a regular point at \(p\equiv1\bmod8\)

Here both \(-1\) and 2 are squares. At target 0 choose a factor conic \(x^2-i z^2=5(1-i)\), \(i^2=-1\). At target 25 use one of the displayed conics. Both are nonsingular nonzero-level quadratic equations, with at least \(p-1\) affine points, and at most nine points can have both quartic inputs critical. Thus either has a regular point.

At any other target \(t\ne0,25,50\), the projective quartic \(F(x)+F(z)=t\) is smooth: singular affine values are only sums of \(0,25\), and its four geometric infinity points are smooth. Its genus is three. The [Hasse–Weil bound](https://math.mit.edu/~poonen/papers/Qpoints.pdf#page=220) guarantees an affine point for \(p\ge43\) after discarding at most four points at infinity. It is automatically regular.

At \(t=50\) there is a single ordinary node \((0,0)\), since its quadratic part is \(-10(x^2+z^2)\). The quartic is geometrically irreducible. To verify this, over \(\overline{\mathbb F}_p(x)\) write it as \(z^4-10z^2+C\) with \(C=(x^2-5)^2-25\). A linear factor would pair with its opposite, so any factorization gives two monic quadratic factors. If both have zero linear part then \(100-4C\) is a square in that field; if their linear parts are nonzero and opposite, the absence of a linear term in the product forces equal constant terms, so \(C\) is a square. Neither is a square: \(C=x^2(x^2-10)\), while \(100-4C=4(50-(x^2-5)^2)\) has simple roots in the algebraic closure. The normalization therefore has genus two. Discard the at most two branches over the node and the at most four infinity points; Hasse–Weil again leaves a regular point for \(p\ge43\). The finite primes \(17,41\) are covered by a direct check of \(A+A_{\rm reg}\):
~~~js
for(const p of [17,41]){
  const m=x=>(x%p+p)%p, A=new Set(), R=new Set();
  for(let x=0;x<p;x++){
    A.add(m((x*x-5)**2));
    if(m(4*x*(x*x-5))) R.add(m((x*x-5)**2));
  }
  const sums=new Set();
  for(const a of A)for(const r of R)sums.add(m(a+r));
  if(sums.size!==p) throw Error(p);
}
~~~
Lifting the simple occupied input proves the two-slot result at all depths. This classification is local; it makes no claim about representing positive integers by a bounded number of nonnegative-index simplex numbers.
