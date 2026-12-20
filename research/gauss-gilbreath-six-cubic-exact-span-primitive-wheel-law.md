# Exact-span wheel law for six-site cubic escapes

[Neményi's six-site census](https://github.com/eliottcassidy2000/math/blob/820b9025856ecd51c00c2c10423015fac1ee5731/research/nemenyi-gilbreath-six-cubic-minimum-170-and-shape-density.md) gives the cumulative density and primitive density. On a **single** span \(10n\), let \(A(n)\) count admissible passing shapes and \(P(n)\) count just those with primitive half-gaps. Count oriented shapes, not translations. Then
\[
 A(n)=\left(\frac15+\frac{\mathbf1_{5\mid n}}{100}\right)n^2+O(n),\qquad
 P(n)=\left(\frac15-\frac{\mathbf1_{3\mid n}}{15}\right)n^2
           \prod_{\ell\mid n,\;\ell\notin\{3,5\}}(1-\ell^{-2})
           +O(n\log(2n)).
\]
In the product \(\ell\) is prime. Five gives an excess at fixed span, but its excess disappears *exactly in the leading density* after requiring primitive gaps. Three does the opposite: it has no effect on the unconditional span density, but changes the primitive density when \(3\mid n\).

Use the balanced-slope classification and exceptional-hyperplane bound in the linked proof. For signed curvature \(\epsilon=\pm1\), coordinates \((n,q,r)\) have half-gaps
\[
 (n+2\epsilon r,\ n+\epsilon(r-q),\ n-\epsilon q,\
 n-\epsilon r,\ n+2\epsilon(q-r)).
\]
For convex shapes the domain is \(0<r<q<n\), area \(n^2/2\). For concave shapes the independent coordinates \(r,q-r\) each lie between 0 and \(n/2\), area \(n^2/4\). The stated exceptional hyperplanes are homogeneous; a proper plane either misses the section \(n>0\) or cuts it in at most a line. Their lattice loss is \(O(n)\). Counts in each residue class modulo 15 thus equal the total area \(3n^2/4\) times its normalized density with error \(O(n)\).

At fixed \(n\), the numbers of good \((q,r)\) classes modulo 3 are \((3,3,3)\) over \(n=0,1,2\); modulo 5 they are \((21,20,20,20,20)\). Concave and convex have the same table by replacing \((q,r)\) with \((-q,-r)\). This is a two-loop residue test: for each \(0\le q,r<\ell\), start with 0 and take the five cumulative sums of the displayed gaps, admitting the pair exactly when not all \(\ell\) residues appear. CRT yields the first formula.

For the second formula the half-gap gcd is \(\gcd(n,q,r)\), so only primes dividing \(n\) can remove a shape. At \(\ell=3,5\) dividing \(n\), the residue pair \((0,0)\) passes the wheel and is the sole pair lost to the primitive condition there. Thus the 5-factor is always \(20/25\), and the 3-factor is \(1/3\) or \(2/9\) according as \(3\nmid n\) or \(3\mid n\). For the other primes apply Möbius inversion over divisors \(d\mid n\) coprime to 15. Their scaling by \(d\) is invertible on both wheel patterns and preserves the homogeneous chamber exclusions; each count has error \(O(n/d)\) after scaling. Summing errors over divisors is bounded by the harmonic sum \(O(n\log(2n))\). The area coefficient and local probabilities give exactly the displayed leading term.

This sharpens the shape census by retaining the named span, as in the [short-cycle length capacity ledger](https://github.com/eliottcassidy2000/math/blob/d04e2df7303383763f10870c42d265967b770203/05-knowledge/results/chanpak_vitali_short_fiber_capacity_20261209.md). It does not predict how often the shapes occur on actual consecutive primes, and does not concern the leading-one wall.
