# Four Pollock centers at the quarter-power scale with anchor constant \(192^{1/4}\)

**Proved, with a restricted optimality statement.** Infinitely many squarefree fields have four distinct positive primitive Pollock chart centers, with exact gaps \(0,2,8,128\), in a fixed band \(|j|\le7\sqrt N\), \(N=\sqrt{D/3}\). The smallest offset satisfies
\[
                  s/N^{1/4}\longrightarrow 192^{1/4}=3.722419\ldots .
\]
This improves the anchor constant 1296 and band constant 217 of the [earlier four-center construction](pollock_quarter_power_anchor_exponent_sharp_four_centers_20261211.md). It is **optimal for three positive gaps in one squareclass**, assuming a fixed square-root band and \(s\asymp N^{1/4}\). It does not optimize mechanisms using multiple squareclasses.

## 1. A one-squareclass triple factors into eight linear terms

The common radicand condition is \(c^2-16s^2=3D\), where \(c\) is the anchored center and \(s>0\) its offset magnitude. For three positive half-gaps \(\kappa a_i^2\), \(a_1<a_2<a_3\) and squarefree \(\kappa\), put \(r_i=1/a_i^2\) and \(w_i=2|j_i|/a_i\). Then
\[
 w_i^2=\kappa c+4s^2 r_i+\kappa^2/r_i.
\]
A fixed rational linear form in the three \(w_i\) that kills the vectors \(1,r_i\) has size \(O(N^{-1/2}+s^4/N^{3/2})=o(1)\) by expansion of the square root. Since the fixed band makes the half-gaps bounded and the rational denominators are bounded, the form vanishes exactly for sufficiently large \(N\). Thus \(w_i=U+V r_i\). The derivative sign of \(w_i^2\) in the three \(r_i\) makes \(V>0\) when \(s\to\infty\). Comparing coefficients of
\[
 V^2r^3+(2UV-4s^2)r^2+(U^2-\kappa c)r-\kappa^2
\]
with its roots \(r_1,r_2,r_3\) gives
\[
 P=a_1a_2a_3,\quad T=\sum_{i<j}a_i^2a_j^2,\qquad
 V=\kappa P,\quad U=\frac{4s^2-\kappa^2 T}{2\kappa P},\quad
 c=\frac{U^2-\kappa^2\sum_i a_i^2}{\kappa}.
\]
Consequently the normalized anchor constant is \((3\kappa^3P^2/4)^{1/4}\). This follows from \(c\sim 4s^4/(\kappa^3P^2)\) and \(c\sim3N\).

The two quartics \(c\pm4s\) split completely. Put \(x=\kappa a_1a_2,y=\kappa a_1a_3,z=\kappa a_2a_3\); the polynomial with roots \(\epsilon_1x+\epsilon_2y+\epsilon_3z\) for \(\prod\epsilon_i=+1\) equals
\[
 t^4-2(x^2+y^2+z^2)t^2-8xyz\,t
       +(x^2+y^2+z^2)^2-4(x^2y^2+x^2z^2+y^2z^2).
\]
At \(t=2s\) this is \(4\kappa^3P^2(c-4s)\); switching sign product gives \(4\kappa^3P^2(c+4s)\). This turns the squarefree test on the critical quartic center into the linear-square sieve. A factor collision is still a separate local check and cannot be dropped.

## 2. The smallest triple

Take \(\kappa=1\), \((a_1,a_2,a_3)=(1,2,8)\). Then
\[
 U=(s^2-81)/8,\qquad c=U^2-69,\qquad
 |j_i|=(U+16)/2,\ U+4,\ 4U+1 .
\]
The product identity reduces to
\[
                    D=\frac{\prod_{m\in\{3,5,11,13\}}(s-m)(s+m)}{3\cdot4096}.
\]
At \(s=279\), \(U=9720\), \(c=94478331\), and \(D=2975385009100035\). Its prime factors are the distinct primes \(3,5,7,19,23,29,47,67,71,73,137\). The signed offsets at gaps \(0,2,8,128\) are \(-279,4868,-9724,-38881\). These give positive primitive cubic charts. One checks this using \(b=(C-4j)/3,\ d=C+4j\) at center \(C\) and
\((b(b+3j)^2,\ d j^2,\ (b+2j)(b^2+bj-5j^2))\); parity and the congruences can then be frozen on a single progression through \(s=279\).

More precisely, take the step of the progression divisible by the fixed denominator \(3\cdot4096\), times \(p^2\) for every prime dividing a difference of two distinct shifts among \(\{\pm3,\pm5,\pm11,\pm13\}\), and for \(p\le 8\). Enlarge it by a fixed factor if needed for the chart integrality conditions; the seed passes every frozen gate. For each remaining prime the eight factor roots are distinct, and avoiding square divisibility removes exactly eight classes modulo \(p^2\). The finitely many local gates have positive density, and the square tail for linear factors among the first \(X\) progression parameters is \(O(X/P+\sqrt X)\) for excluded primes above \(P\). Thus a positive density of progression parameters gives squarefree \(D\), in particular infinitely many distinct fields (indeed \(\gg Y^{1/8}\) of radicand at most \(Y\)). Positivity is automatic for large \(s\) since the centers grow like \(s^4\) but each other offset is \(O(s^2)\). The largest offset ratio to \(\sqrt N\) tends to \(4\sqrt3<7\).

For optimality in this triple mechanism, if \(\kappa\ge2\) then \(\kappa^3P^2\ge 8\cdot6^2>256\). With \(\kappa=1\), a competitor \(P<16\) must be one of \((1,2,a)\), \(a=3,\ldots,7\), or \((1,3,4),(1,3,5)\). The first gap forces \(U\) integral by \(2|j_1|=U+P\). With exactly one even index, its \(a_i U+P/a_i\) is odd. If all indices are odd, \(4s^2-T\) is odd, so \(U=(4s^2-T)/(2P)\) is not integral. The remaining two cases \((1,2,4)\) and \((1,2,6)\) require \(U\) even, and then \(s^2\equiv5\bmod8\) and \(s^2\equiv10\bmod12\), respectively. Both are impossible. Hence \(P\ge16\), attained by the squarefree family above.

Exact seed replay (JavaScript):
~~~js
const s=279n,U=(s*s-81n)/8n,c=U*U-69n,D=(c*c-16n*s*s)/3n;
const P=[3n,5n,7n,19n,23n,29n,47n,67n,71n,73n,137n];
const g=[0n,2n,8n,128n],js=[-s,(U+16n)/2n,-(U+4n),-(4n*U+1n)];
if(P.reduce((a,p)=>a*p,1n)!==D||new Set(P).size!==P.length||
P.some(p=>{for(let k=2n;k*k<=p;k++)if(p%k===0n)return true;return false;}))
 throw Error("squarefree");
for(let i=0;i<g.length;i++){
 let C=c+g[i],j=js[i],b=(C-4n*j)/3n,d=C+4n*j;
 let x=b*(b+3n*j)**2n,y=d*j*j,z=(b+2n*j)*(b*b+b*j-5n*j*j);
 if((C-4n*j)%3n||b*d!==D||x<=0n||y<=0n||z<=0n||
    9n*(2n*x**3n+2n*y**3n+z**3n)!==(2n*x+2n*y+z)**3n)throw Error("chart");
}
~~~

## Addendum: exact density over all anchors for this packet

The whole packet is integral with odd center exactly when \(s^2\equiv1\bmod16\): \(U\) must be even and this suffices for all four offsets to be integral. Then \(U\equiv2s^2\bmod3\), so \(c^2\equiv s^2\bmod3\) and \(D\) is integral. At each center choose the available sign giving \(C\equiv4j\bmod3\), using \(C^2\equiv j^2\bmod3\); the two chart factors are then odd. All these choices are positive for large \(s\).

Over all positive integer \(s\) the resulting squarefree density is
\[
 \delta=\frac14\cdot\frac19\cdot\frac8{25}\cdot\frac{31}{49}
           \left(1-\frac{17}{121}\right)\left(1-\frac{19}{169}\right)
                     \prod_{p\ge17}\left(1-\frac8{p^2}\right).
\]
The factor \(1/4\) is the integrality gate and \(D\) is then odd. At 3 a unit \(s\) makes three numerator factors vanish modulo 3; at \(3\mid s\) only \(s\pm3\) vanish, and both valuations are one exactly when \(s\equiv0\bmod9\). At 5 there are two single root classes, each allowing four lifts. At 7 there are four single and one missing class, allowing \(4\cdot6+7=31\) lifts. At 11 and 13 there is one repeated and six single classes; larger primes have eight distinct roots. Direct enumeration of the eight linear factors modulo \(p^2\) for \(p=5,7,11,13,17\) gives \(8,31,104,150,281\) good residues. The same linear-form tail estimate makes the product exact. Since \(D(s)\) is eventually increasing, the count up to \(Y\) is asymptotic to \(\delta(12288Y)^{1/8}\). This combines all admissible anchors rather than only the [independently analyzed fixed progression](nemenyi_pollock_quarter_power_minimal_single_class_packet_20261211.md).
