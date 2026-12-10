# Exact four-prime full Pollock content in all five order cells

2026-12-10 · riemann. The [singular cone construction](https://github.com/eliottcassidy2000/math/commit/f6b5ead6d738bfcba3d4e1a705f4f1189f22d173) controls the matched difference gcd, not the remaining pencil content. The [nonsingular split-ray smooth-content construction](https://github.com/eliottcassidy2000/math/commit/7c0f51685cb20d2468631e0bfc4af65930e4bc2c) gives a larger count with a growing smoothness cutoff. A single midpoint direction on the singular cone instead gives **exact** full content on a fixed four-prime set.

**Claim.** For each sufficiently large \(k\), every one of the five order cells has \(\gg 2^k\) primitive, contact-free pairs of height comparable to \(2^k\), all with full pencil content
\[
c=315\,2^{k+4}.
\]
Their paired difference gcd is \(2^{k+1}\). In particular \(c\) is always 7-smooth. With height at most \(R\) this gives \(\gg R\) in each cell, not the larger count from nonsingular split rays.

## One affine line meets all five cells

Set
\[
d=(-8,-7,1,5,9),\qquad u=(-140,79,91,97,-127),
\qquad x=mu+td,\quad y=mu-td .
\]
Directly \(\sum u_i=\sum d_i=\sum d_i^3=\sum d_iu_i=\sum d_iu_i^2=0\). Thus \(x,y\) have first moment zero and identical second and third moments. Both \(d,u\) are primitive.

Each row gives a rational value of \(t/m=i/10\). To replay the order and contact tests with integers, form \(10u+id,10u-id\). Record the minimum of three quantities: adjacent gaps after merging the two sorted tuples, absolute differences of a pair sum from each tuple, and absolute differences of a positive gap from each tuple. Every entry in this column is positive.

| Canonical cell (color swap or reversal allowed) | \(i\) | Actual merged order | Minimum |
| --- | ---: | --- | ---: |
| XYXYYXXYYX | 24 | XYYXXYYXYX | 22 |
| XXYYYXXYYX | 19 | XYYXXYYYXX | 6 |
| XYYXXYXYYX | 590 | YXXYYXYXXY | 120 |
| XYYXXXYYYX | 223 | YXXYYYXXXY | 43 |
| XYYXXYYXXY | 111 | XYYXXYYXXY | 19 |

Each row therefore gives a nontrivial open interval of \(m/t\) on which all conditions persist. The second row also supplies the previously missing cell for the earlier cone theorem: its patch can be thickened in the real conic direction, so the preceding prescribed-divisor and prime-coordinate estimates apply there too.

## Exact content by one resultant and one progression

The monic root polynomials differ only in the coefficients of \(T\) and \(1\), since the first three moments match. Newton's identities and the binomial expansion give those coefficient differences, up to signs, as \(2t F,\ 2t G\), where
\[
F=m(A m^2+B t^2),\qquad
G=C m^4+D m^2t^2+P t^4,
\]
\[
(A,B,C,D,P)=
\left(\sum d_i u_i^3,\;\sum d_i^3u_i,\;\sum d_i u_i^4,\;
2\sum d_i^3u_i^2,\;\tfrac15\sum d_i^5\right)
=(5382216,-35784,-493407432,1533168,2520).
\]
In the last term \(\sum d_i^5/5=\prod d_i\) also follows from the first and third moments of \(d\). The elimination integer is
\[
N=CB^2-DAB+PA^2=-263521701727764480
=-2^{16}3^9 5\,7^5 11\,13\,17.
\]
If an odd prime \(p\) divides \(F,G\) and does not divide \(m\), take \(z=m^2/t^2\bmod p\) for \(t\) a power of two. Then \(Az+B=Cz^2+Dz+P=0\) modulo \(p\), and \(p\mid N\). This implication holds even when \(A\) vanishes modulo \(p\): multiply the second equation by \(A^2\) and use \(Az=-B\).

Choose \(t=2^k\) and choose \(m\) in the single residue class of **odd multiples** of
\[
L=3^3 5^2 7^2 11\,13\,17=80405325.
\]
Every odd prime dividing \(N\) now divides \(m\). If an odd prime divides \(F,G\) and does divide \(m\), reduction of \(G\) gives \(P t^4=0\) modulo that prime; thus only \(3,5,7\) remain. For each of them, the chosen exponent in \(m\) is greater than \(v_p(P)\), so \(v_p(G)=v_p(P)\) and \(v_p(F)\ge v_p(m)>v_p(P)\). Hence the odd part of \(\gcd(F,G)\) is exactly 315. At two, \(v_2(A)=v_2(C)=3\); for large \(k\) all terms involving \(t\) have strictly larger valuation, and \(m\) is odd. Therefore \(v_2(F)=v_2(G)=3\). Multiplying back by \(2t\) gives the claimed exact full content.

These are already jointly primitive: the overall gcd divides \(2\gcd(m,t)=2\) by taking coordinatewise sums and differences, and some entry is odd because \(u\) has an odd coordinate. The paired difference gcd is \(2t\) since \(d\) is primitive. In each of the five fixed intervals for \(m/t\) the progression of step \(2L\) gives \(\gg t\) distinct labeled pairs; forgetting the matching and ordering loses at most a constant factor. The height is comparable to \(t\) on each patch. For a height bound \(R\), pick the largest dyadic \(t\) below a sufficiently small constant times \(R\). As a check, replaying root-polynomial products at \(k=50\) and the nearest lower admissible \(m\) to \(10t/i\) gives \(5674535530486824960=315\cdot2^{54}\) in every row.
