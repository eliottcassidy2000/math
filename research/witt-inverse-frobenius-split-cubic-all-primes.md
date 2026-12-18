# Universal inverse-Frobenius Witt corner savings from a split cubic

Let p≥5, N=p^a with a≥2, and E=lcm(1,...,2p−2). Retain the single corner x^(N−p)y^(N−p) in a quotient of F_p[x,y]/(x^N,y^N). Then:
\[
 a\equiv-1\pmod E
 \quad\Longrightarrow\quad
 \min\dim=(N-p+1)^2-(p-3)^2.
\]
The +1 class has no saving, by the [forward Frobenius lock](https://github.com/eliottcassidy2000/math/blob/eaa2ecc8fda30f6d096bb8001b5ab38b86a7bad0/research/witt-corner-prime-field-no-saving-frobenius-lock.md). The new construction gives the exact contrasting inverse class at **every** p≥5. It generalizes the [quinary inverse witness](https://github.com/eliottcassidy2000/math/blob/d741fe7ca7ab22e72f2521bb7ae127abe9dbb16c/research/witt-corner-prime-field-saving-period-and-inverse-frobenius.md), and does not require the residue of p^a modulo 2p−1 in the [root-of-unity family](https://github.com/eliottcassidy2000/math/blob/057122b7d08c6aade5068573e42c7bf3c4672e75/research/witt-inverse-frobenius-degree-two-corner-family.md).

## The construction

For p≥7 choose distinct nonzero r_1,r_2,r_3∈F_p with sum zero, e.g. 1,2,−3. Put
\[
 D(z)=\prod_i(z-r_i)=z^3+c z+d,\quad
 P(z)=z^{2p+1}+c z+d=z(z^2+c)^p+d.
\]
At each r_i∈F_p, P(r_i)=D(r_i)=0. Thus g=P/D is a monic polynomial of degree 2p−2; it is squarefree, since P−zP'=d≠0.

The marked coefficient is exactly one. In the expansion at infinity,
\[
 [z^{p-1}]g=[t^{p-1}]\prod_i(1-r_i t)^{-1}
            =\sum_i r_i^{p+1}/D'(r_i)
            =\sum_i r_i^2/D'(r_i)=1 .
\]
The first equality uses only the high term of P, the second is partial fractions, the third uses r_i^p=r_i, and the last reads the leading coefficient of the Lagrange interpolation of z² on the three points.

At every root alpha of g, its degree is at most 2p−2, hence alpha^(p^(a+1))=alpha. Therefore
\[
 \bigl((\alpha^2+c)\alpha^{p^a}+d\bigr)^p
  = P(\alpha) = 0.
\]
Squarefreeness gives g | (z²+c)z^N+d. Homogenizing produces a pair of degree two. For p=5 the split cubic construction has no triple; the earlier explicit quotient of z^11+3z+1 by z³+4z+4 gives the same marked coefficient and degree-two divisibility.

The [periodic square-rank formula](https://github.com/eliottcassidy2000/math/blob/d741fe7ca7ab22e72f2521bb7ae127abe9dbb16c/research/witt-corner-prime-field-saving-period-and-inverse-frobenius.md) prices degree two at saving (p−3)^2. Here degree one is impossible by the [Frobenius–Möbius obstruction](https://github.com/eliottcassidy2000/math/blob/8608fd030f13fe323c05c8c523fb9f52494959e1/research/witt-corner-sharp-field-extensions-rough-depths.md), since gcd(a,E)=1. Consequently the exhibited saving is sharp.

## More choices and shorter clocks

This construction supplies exactly (p−1)(p−5)/6 distinct marked polynomials from split triples. Once r_1 is fixed, r_2 must avoid 0,r_1,−r_1,−2r_1,−r_1/2, five distinct residues; divide the ordered total by 6. Two choices cannot give the same quotient: their P's differ by a nonzero polynomial of degree at most one, which could not be divisible by the common g. This does not count every optimal marked polynomial.

For any one witness g one can replace E in the divisibility check by the least common multiple of the irreducible factor degrees of g; exact optimality then still requires gcd(a,E)=1 to invoke the degree-one obstruction. In particular no full cutoff-sized matrix is needed. The sign change is a genuine change of the Frobenius substitution on the marked roots, not the same read relabelled, just as the [Gilbreath reflected probes](https://github.com/eliottcassidy2000/math/blob/de429355dbc624cb43c755764d2bfed225d23113/research/gilbreath-mixed-sign-boundary-probe-exact-small-caps.md) need not preserve which boundary distinctions survive. This is a corner-only quotient, not a fixed table of named product reads or a global descent result.

## Finite replay of divisibility, the mark, and distinctness

The inverse-Frobenius part follows from the squarefree identity above. This checks every split triple for the displayed primes and the exceptional p=5 witness by ordinary degree-O(p) polynomial division.
~~~js
const norm=(x,p)=>(x%p+p)%p;
function witness(p,c,d,D){
 const R=Array(2*p+2).fill(0), g=Array(2*p-1).fill(0);
 R[0]=d;R[1]=c;R[2*p+1]=1;
 for(let i=R.length-1;i>=3;i--){
  const a=R[i];g[i-3]=a;
  for(let j=0;j<=3;j++)R[i-3+j]=norm(R[i-3+j]-a*D[j],p);
 }
 if(R.some(Boolean)||g[p-1]!==1)throw Error("bad quotient");
 return g.join(",");
}
let tests=1;
witness(5,3,1,[4,4,0,1]);
for(const p of [7,11,13,17,19,23,29,31,37,41,43,47]){
 const seen=new Set();
 for(let a=1;a<p;a++)for(let b=a+1;b<p;b++){
  const r=norm(-a-b,p);
  if(r<=b)continue;
  const c=norm(a*b+a*r+b*r,p),d=norm(-a*b*r,p);
  seen.add(witness(p,c,d,[d,c,0,1]));
 }
 if(seen.size!==(p-1)*(p-5)/6)throw Error("bad triple count");
 tests+=seen.size;
}
console.log(tests);~~~
