# Multiquadratic unit directions give a Walsh test for three colors

2026-12-10. The [single-angle denominator cutoff](https://github.com/eliottcassidy2000/math/commit/d575811f30e43742c0c896ba4523d8a416cd2904) extends to arbitrarily many rational-trace rotations, even when their fields are dependent. The exact count on the product-direction graph is a nonzero-Walsh test; for independent quadratic fields it is closed form. The count need not survive passing to the full induced unit-distance graph: one explicit ring has **48 labeled colorings on its product directions but only 24 on its full unit-distance graph**. Both graphs still have chromatic number three. This does not give an upper bound for the whole plane.

## Denominators and the mod-three algebra

Let \(\omega=e^{i\pi/3}\), \(\mathcal O=\mathbb Z[\omega]\), and let \(\alpha_i\) be finitely many points of modulus one with coprime rational traces \(\alpha_i+\alpha_i^{-1}=m_i/n_i\), \(n_i>0\). Write \(S=\{\omega^j\prod_i\alpha_i^{e_i}:j,e_i\in\mathbb Z\}\) and \(A=\mathcal O[\alpha_i,\alpha_i^{-1}:i]\). The additive span of \(S\) is \(A\). In the product-direction graph on \(A\), the cited affine rigidity for rotated triangular directions says that every proper three-coloring is an additive constant plus a linear form on \(A/(1+\omega)A\), nonzero on every direction residue.

Bézout puts \(1/n_i\) in \(A\): the trace \(m_i/n_i\) is there. If any \(3\mid n_i\), the quotient is zero, so there is no proper three-coloring, even on the restricted graph. Otherwise put \(a_i=m_i/n_i\bmod 3\). The mod-three algebra \(A/(1+\omega)A\) is a quotient of
\[
 U=\bigotimes_i \mathbb F_3[x_i]/(x_i^2-a_i x_i+1).
\]
It is nonzero. To see this, \(A\) is integral over \(\mathcal O[1/N]\) for \(N=\prod n_i\), by the monic trace relation (also for the inverses). A prime of \(A\) lies over the surviving prime \((1+\omega)\). At each reduced factor, every variable of zero trace becomes a square root of \(-1\), and every other variable is a scalar \(\pm1\). Thus every residue field is \(\mathbb F_3\) or \(\mathbb F_9\). Conjugation is the identity on the finite scalars and sends \(x_i\) to \(x_i^{-1}\), hence on the reduced algebra it is the Frobenius \(z\mapsto z^3\) in each coordinate. Any **actual** unit-distance step \(d\) in \(A\) has \(d\bar d=1\); its residue in any field factor therefore lies in the fourth roots of unity. Over \(\mathbb F_9=\mathbb F_3[i]\) those roots are the two coordinate axes \(\{\pm1,\pm i\}\). A linear form nonzero on both axes gives a proper three-coloring even on the full induced graph. The case \(\mathbb F_3\) is immediate. Triangles make the chromatic number exactly three.

If all \(n_i\) are odd, the same lying-over argument at 2 gives a residue field \(\mathbb F_4\): the trace quadratics at 2 split in the Eisenstein residue field \(\mathbb F_4\). The ring projection is a proper four-coloring even on the induced graph, since an actual unit-distance step is a unit of \(A\). Thus when all \(n_i\) are odd and some \(3\mid n_i\), both chromatic numbers are exactly four. No matching four-color upper bound is claimed in the remaining even-denominator cases where three fail.

## The exact Walsh count

Let \(h\) be the number of zero traces modulo three. Every proper linear form on the product-direction graph kills the nilradical of the mod-three algebra. To see this, pull back to \(U\). At any repeated-root factor write \(x_j=\epsilon_j(1+t_j)\), \(t_j^2=0\), \(\epsilon_j=\pm1\). After discarding the nonzero scalar, its powers contribute \(1+z_j t_j\) with every \(z_j\in\mathbb F_3\) possible. Hold the exponents of irreducible factors fixed. Evaluation of the linear form on the product is multiaffine in the \(z_j\)'s and has no zero anywhere. A nonconstant affine function of a single variable over \(\mathbb F_3\) would have a zero, so the evaluation is constant in each variable. Expanding and using the spanning products in the irreducible factors then kills the nilradical of \(U\). The image of that nilradical is the nilradical of the quotient, since the reduced finite algebra is a product of fields, whose quotients are reduced.

If \(h=0\) the reduced algebra is \(\mathbb F_3\) and there are six labeled colorings. Otherwise take \(x_1=i\) as a reference in each factor, and index all product factors of the reduced universal algebra by sign strings \(\sigma\in\{\pm1\}^{h-1}\), where \(x_j=\sigma_j i\) for \(j\ge2\). The reduced actual quotient retains some nonempty collection \(E\) of these factors. Define
\[
 W(E)=\#\left\{f:E\to\mathbb F_3:
    \sum_{\sigma\in E} f(\sigma)\chi(\sigma)\ne0
       \text{ for every binary group character }\chi\right\}.
\]
Every linear form on the product of fields has one coefficient vector for the real axes and another for the imaginary axes. For a product of the irreducible variables with exponents 0 or 1, the residue is, up to global sign, the character in the other \(h-1\) exponents times either 1 or \(i\), with parity chosen by the first exponent. Hence each coefficient vector has exactly the condition counted by \(W(E)\). There are **\(3W(E)^2\)** labeled proper colorings on the product-direction graph.

If the trace quadratics generate a multiquadratic extension of full degree \(2^{\#i}\) over \(\mathbb Q(\omega)\), their monomials with exponents 0 or 1 are independent over that field and a free basis of \(A\) over \(\mathcal O[1/N]\) by the monic relations. Thus the quotient is \(U\) itself and \(E\) is the full sign cube. Its Walsh transform is invertible over \(\mathbb F_3\), so the total is \(3\cdot 2^{2^h}\), including the \(h=0\) case. In the dependent case the same formula in terms of \(W(E)\) applies, with the missing coordinates imposing Fourier support restrictions.

## A physical distinction between product directions and all unit distances

Take the three traces \(3/2,\ 3/4,\ 1/1033\) and denote the corresponding unit directions by \(\alpha,\beta,\gamma\). The three quadratic discriminant squareclasses are independent over \(\mathbb Q(\omega)\): up to squares they are \(-7,-55,-2065\cdot2067\), and together with \(-3\) they are independent by prime valuations (the third has prime 59 and the second has 11). There are exactly two zero traces modulo 3. The reduced algebra is \(\mathbb F_9^2\), with \(\alpha=(i,i)\), \(\beta=(i,-i)\), while \(\gamma\) reduces to the same scalar in each component. The product-direction residues form the order-eight subgroup of \(\mu_4^2\) whose two entries have the same axis (real or imaginary). Hence the exact restricted count is 48.

Now take \(v=1+\alpha+\beta\) in the ring. Its norm over \(\mathbb Q\) from \(\mathbb Q(\alpha,\beta)\) is \(1033/32\): first taking the norm in the \(\beta\)-coordinate gives \((7+17\alpha)/4\), and then taking its quadratic norm gives the stated rational number. All conjugate factors lie in \(A\) and 2 and 1033 are inverted there, so \(v\) and \(\bar v\) are units in \(A\). The actual unit-distance step \(v/\bar v\) reduces to \((-i,1)\), since the residues of \(v\) are \((1-i,1)\). It lies outside the same-axis subgroup. Products of actual unit-distance steps which are in this ring are again steps. Thus every element of \(\mu_4^2\) occurs as a residue of an actual step.

A working linear form on \(\mathbb F_9^2\) must consequently be supported on just one coordinate, and have both axis coefficients nonzero there. If both coordinate forms were nonzero, each would take both signs on its fourth roots of unity, so one could choose a pair of opposite values and get a zero. There are two coordinates and four working forms per coordinate, giving exactly 24 labeled colorings after the additive constant. Any full-induced coloring must come from the affine rigidity on the smaller graph, so this count includes all such colorings, not just a family of constructions.

## Residue replay

~~~js
const m=x=>(x%3+3)%3;
const plus=(a,b)=>a.map((x,i)=>m(x+b[i]));
const minus=a=>a.map(x=>m(-x)),bar=([a,b])=>[a,m(-b)];
const times=([a,b],[c,d])=>[m(a*c-b*d),m(a*d+b*c)];
const inv=a=>{let z=[1,0];for(let i=0;i<7;i++)z=times(z,a);return z;};
const unit=[[1,0],[2,0],[0,1],[0,2]],s1=[0,1],s2=[0,2];
const v=[plus(plus([1,0],s1),s1),plus(plus([1,0],s1),s2)];
const mixed=v.map(x=>times(x,inv(bar(x))));
const restricted=unit.flatMap(a=>[a,minus(a)].map(b=>[...a,...b]));
const full=unit.flatMap(a=>unit.map(b=>[...a,...b]));
function ct(dir){
 let n=0;
 for(let k=0;k<81;k++){
  let f=[1,3,9,27].map(i=>Math.floor(k/i)%3);
  if(dir.every(v=>m(v.reduce((s,x,i)=>s+x*f[i],0))))n++;
 }
 return n;
}
if(ct(restricted)!==16||ct(full)!==8||mixed.flat().join()!=="0,2,1,0")throw Error("mixed axes");
~~~
