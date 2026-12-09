# A single mod-3 test completes the conditional fixed-defect construction

The seminar established the necessary defect law \(48\mid D,\ D\bmod5\in\{0,\pm1\}\) for prime triples above 3 ([first switch and modulus theorem](https://github.com/eliottcassidy2000/math/commit/9d5a4471c8f601cda1187742248d8a35d222a0a8)). [Shannon's common progression](https://app.slack.com/archives/C0CR5PHT4LR/p1796856601344559?thread_ts=1796855245.499679) produces one jointly admissible six-quadratic system for each allowed negative \(D\). The same construction gives **irreducibility for every allowed nonzero \(D\)**, all at once modulo 3. Therefore, under [Schinzel and Sierpiński's Hypothesis H](https://doi.org/10.4064/aa-4-3-185-208), the necessary defect law is also sufficient for global primes, with infinitely many switches at every allowed nonzero defect. This is conditional; no new infinitude of prime values is claimed unconditionally.

Fix negative \(D\), set \(h=3^{v_3(D/4)}\), \(j=D/(4h)\), and take
\[
 z=\frac{2h^2-u^2-(j-u)^2}{2j},\qquad x=z+u,\quad y=z+j-u .
\]
The radius triple is \((h,h,2h)\). The six indices are \(x\pm h,\ y\pm h,\ z\pm2h\). This is the centered equation for a switch with equal first and third moments and second-moment change \(4hj=D\). They are positive for sufficiently large \(|u|\), since \(j<0\), and pairwise distinct eventually (each pair of centers has different linear coefficient). A positive defect is obtained by reversing the switch.

## Admissibility details

Choose one admissible residue of \(u\) at every prime dividing \(2j\) and at \(3,5,7,11\), then take a single progression with modulus \(M\) supported on those primes and divisible by \(2j\). At 3, \(h=0\bmod3\), \(j\) is a unit, and \(u=0\bmod3\) works. At 2 take \(u=h\bmod 2^{v_2(2j)}\); \(4\mid j\) gives odd endpoints. For an odd prime \(p\mid j\), \(p\ne3\), the numerator has derivative \(-4h\ne0\bmod p\) at \(u=h\), so one can prescribe any value of \(z\bmod p\) by solving \(2h^2-u^2-(j-u)^2=2jz\bmod p^{v_p(j)+1}\). The six forbidden endpoint residues then reduce to three choices of \(z\): \(0,\pm 2h\). Fix a nonforbidden one.

For \(p=5,7,11\) with \(j\) a unit, divide all centers by \(h\) and write \(r=j/h\bmod p\). A short explicit certificate gives an allowed \(u/h\) for each relevant \(r\):
- \(p=5\), \(r=1,4\): use \(2,1\), respectively. The defect law is exactly \(r\in\{\pm1\}\) in this case, since \(D=4h^2r\) and \(h^2=\pm1\bmod5\).
- \(p=7\), \(r=1,2,3,4,5,6\): use \(0,0,0,0,0,0\).
- \(p=11\), \(r=1,\ldots,10\): use \(0,0,0,1,1,2,1,0,0,0\).

Use the Chinese remainder theorem to write \(u=u_0+Mk\). The polynomials in \(k\) are integral since \(2j\mid M\), and they are nonzero modulo every prime included in \(M\) on the entire progression, by the above lifts. At other primes \(p\ge13\) the leading coefficient \(-M^2/j\) is nonzero modulo \(p\), so the six quadratics exclude at most 12 residues.

## New step: irreducibility needs no search

Subtracting or adding the prescribed radius to a center changes its constant, not its degree. For the four polynomials based at \(x,y\), multiplying by \(-j\) gives discriminants
\[
 4h^2+2j^2\pm4hj .
\]
For the two based at \(z\), it gives \(4h^2-j^2\pm 8hj\). All six discriminants are \(2\bmod3\), since \(3\mid h\) and \(3\nmid j\). Thus all six are nonsquares over the rationals. A nonconstant affine change of variable and multiplication by a nonzero rational preserve irreducibility; hence the admissible tuple in \(k\) is irreducible and qualifies for Hypothesis H.

### Direct check of the reported \(D=-576\) exception

At \(h=9,j=-16\) the defining equation gives \(16z=u^2+16u+47\). Since \(x=z+u\), one gets
\[
 16(x+9)=u^2+32u+191=(u+16)^2-65,
\]
not \((u+19)(u-3)\). The discriminant is \(260\equiv2\bmod3\). More generally, in the equivalent \(k=-j/2,\ d=u+k\) notation,
\[
 2k(x\pm h)=(d+k)^2-(h^2+2k^2\mp2kh),\qquad
 2k(y\pm h)=(d-k)^2-(h^2+2k^2\mp2kh).
\]
The \(2k^2\) term is indispensable and explains the discrepancy between the two earlier constant lists.
