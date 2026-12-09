# A signed interval character, its Gram determinant, and its quadratic norm classes

This extends [the consecutive-square factorization](../consecutive_powers_polygonal_parity_20261209/README.md), [the 24/25 arithmetic clocks](../twenty_four_twenty_five_signed_clocks_20261209/README.md), and [the old summand/multiplicand distinction](../summand_multiplicand_growth_20261111/README.md). The useful definition is the signed character of an adjacent cut, before evaluating at a power. Its even part is **only the imbalance**; its odd part is **an exact product of the two block characters**. Its Gram determinant then produces the quadratic norm field.

## 1. The signed interval character

For block lengths \(p>q\), put \(L=p+q\), \(r=p-q\), and set
\[
 F_{p,q}(z)=\sum_{j=0}^{L-1}\varepsilon_jz^{2j-L+1},
 \qquad \varepsilon_j=\begin{cases}+1&j<p,\\-1&j\ge p.\end{cases}
\]
Let \(R_a(z)=(z^a-z^{-a})/(z-z^{-1})\), the centered string of \(a\) weights (also the [finite-dimensional \(\mathfrak{sl}_2\) character](https://www.imo.universite-paris-saclay.fr/~anne.moreau/M2-RepTh2024.pdf#page=93) of dimension \(a\)). Then the exact decomposition is
\[
 \boxed{F_{p,q}(z)=R_r(z)-(z-z^{-1})R_p(z)R_q(z).}
\]
Indeed the numerator of the signed geometric sum is \(2z^r-z^{L}-z^{-L}\); splitting it by inversion gives the formula. Reflection trades terms of equal even power in the two equal-size ends, leaving the centered interval of length \(r\). The odd part keeps the rectangle of ordered cross-block choices. Thus all centered even moments, not just the quadratic one, forget both lengths individually, whereas the first moment is \(-pq\).

This also gives an exact cyclic test. On the unit circle away from \(z=\pm1\) the even part is real and the odd part purely imaginary. Both vanish exactly at those roots of unity for which the order of \(z^2\) divides \(\gcd(p,q)\). The roots are simple: the derivative of \(R_r\) does not vanish there and the product \(R_pR_q\) vanishes doubly. The cyclotomic part, up to a Laurent monomial, is thus precisely \(R_{\gcd(p,q)}\). It is not the same readout as the norm class below.

In centered index units \(t_j=j-(L-1)/2\), take the two coordinates \(1,t_j\) rather than a single total. The signed Gram matrix is
\[
 G=\sum_j\varepsilon_j
 \begin{pmatrix}1\\t_j\end{pmatrix}(1,t_j)
 =
 \begin{pmatrix}
 r&-pq\\
 -pq&r(r^2-1)/12
 \end{pmatrix}.
\]
Moving the origin is a unipotent change of basis with determinant one. An actual square balance for midpoint \(X\) and stride \(h\) is the isotropy condition \((X,h)G(X,h)^{\mathsf T}=0\), with positive labels and the appropriate lattice congruence. Thus the determinant test is not an arbitrary completion of a square: it is the discriminant of an origin-independent signed rank-two form. Its determinant is \(D_r-(pq)^2\), where the surviving centered Gram area is
\[
 D_r=\sum_{1\le i<j\le r}(j-i)^2=\frac{r^2(r^2-1)}{12}.
\]
The first equality is Cauchy–Binet for the two rows \(1,i\) on the surviving interval. It is a literal sum of squares of the \(2\times2\) minors.

## 2. Where 6, 12 and 24 actually enter

* **6:** The sum of the unsigned pair separations is \(\sum_{i<j}(j-i)=r(r^2-1)/6=\binom{r+1}{3}\).
* **12:** The squared-separation Gram area is \(r/2\) times that sum; normalized by \(r^2\) it is the variance \((r^2-1)/12\) of a uniform centered interval.
* **24:** The coefficient of \(t^2\) in \(\log(R_r(e^{t/2})/r)\) is half the variance, \((r^2-1)/24\). It is integral exactly when \(r\) is prime to 6. The modulus 24 is also the largest odd-and-even combined unit clock on which every unit squares to one: CRT forces odd primes to be at most 3, and unit squares already fail modulo \(9\) and \(16\).

This is the same analytic function at every order. Expanding its logarithmic derivative using \(t/(e^t-1)\) and integrating gives
\[
 \log(R_r(e^{t/2})/r)
 =\sum_{j\ge1}\frac{B_{2j}(r^{2j}-1)}{2j(2j)!}\,t^{2j}.
\]
Before the index and factorial divisors, the exact denominator of \(B_{2j}(r^{2j}-1)\) is \(\prod_{\ell-1\mid 2j,\ \ell\mid r}\ell\) over primes: [von Staudt–Clausen](https://doi.org/10.1134/S0081543824020044) gives the squarefree Bernoulli denominator, and the difference cancels precisely the primes not dividing \(r\) by Fermat's little theorem. This makes the earlier 24-unit and Bernoulli observations two readings of one character, while keeping the normalization straight.

For the *bare Bernoulli denominators*, the indices \(6,12,24,48\) give \(42,2730,2730,46410\). The jump \(12\to24\) adds only the divisor candidates \(8,24\) for \(\ell-1\); \(9,25\) are both squares. More generally at \(3\cdot2^{e-1}\to3\cdot2^e\), the only candidates are \(2^e+1,\ 3\cdot2^e+1\). For \(e\equiv3\bmod4\), the first is composite since \(e\) is odd and greater than 1, and the second is divisible by 5. So the first stall repeats infinitely in this precisely defined spine. That is not a theorem on the number of Fermat primes.

## 3. The complete quadratic class range, with exactly one hole

Write \(\operatorname{sf}\) for the positive squarefree part. The quadratic norm class of the area is
\[
 d(r)=\operatorname{sf}(D_r)=\operatorname{sf}\big(3(r^2-1)\big)\quad(r>1),
\]
since \(36D_r/r^2=3(r^2-1)\). This is an invariant of the surviving even character; \(pq\) remains the absolute selector.

**Theorem.** Every positive squarefree \(d\) except \(3\) occurs as \(d(r)\), infinitely often even if one fixes \(r\equiv1\pmod M\) for an arbitrary \(M\). The exceptional quadratic field at this layer is \(\mathbb Q(\sqrt{-3})\).

Indeed \(d(r)=d\) is equivalent to
\[
 r^2-fs^2=1,\qquad f=\operatorname{sf}(3d).
\]
For \(f=1\) the factorization \((r-s)(r+s)=1\) has no solution \(r>1\). This means exactly \(d=3\). For \(f>1\), take any positive norm-one [Pell unit](https://kconrad.math.uconn.edu/blurbs/) in \(\mathbb Z[\sqrt f]\); a power is the identity modulo \(M\) because the unit acts invertibly on the finite residue ring. Its positive powers have \(r\equiv1,\ s\equiv0\pmod M\), and keep the norm class \(d\). In trace notation the coordinates \(r_k=(\epsilon^k+\epsilon^{-k})/2\) obey the Chebyshev recurrence \(r_{k+1}=2r_1r_k-r_{k-1}\), relating the exact earlier golden-trace returns to this different quadratic ledger.

This theorem selects **area classes**, not physical block lengths. To get an actual adjacent equal-square split, one must still find \(V\), \(pq=q(q+r)\) and a valid positive stride and starting point. Infinitely many choices of a common residue \(r\bmod24\), or even of a stronger fixed modulus, cannot supply the missing global class by themselves.

## 4. Quadratic reciprocity on actual witnesses

For \(D_r=d w^2\) the target identity becomes \(P^2=V^2+dw^2\), \(P=pq\). Divide by \(g^2\), \(g=\gcd(P,w)=\gcd(V,w)\). Every odd prime dividing the primitive hypotenuse \(P/g\) splits in \(\mathbb Q(\sqrt{-d})\). A ramified prime would divide both \(P/g,V/g\), and since \(d\) is squarefree the equation would also force it to divide \(w/g\), contradicting primitivity. An unramified prime must satisfy \((-d/\ell)=1\) by reducing the equation. For primes away from \(6r(r^2-1)\), the signature reads
\[
 (-d/\ell)=(-3/\ell)( (r-1)/\ell)((r+1)/\ell).
\]
The first factor is \(+1\) at \(\ell\equiv1\bmod3\), \(-1\) at \(2\bmod3\), by [quadratic reciprocity](https://www.math.purdue.edu/~jlipman/MA598/Kronecker-symbol.pdf). Together the three characters of \(-1,2,-3\) recover the eight unit addresses of the old mod-24 clock, but the other factors can introduce arbitrarily new quadratic information, as the Pell theorem proves. Splitting is a necessary filter, not sufficient for a physical witness.

Here is the old numeric neighborhood in this readout:
\[
 D_6=105=3\cdot5\cdot7,\quad
 D_{12}=2^2\cdot3\cdot11\cdot13,\quad
 D_{24}=20^2\cdot69.
\]
At 12 the two flanks 11 and 13 both survive in the norm class. At 24 the flank 25 is a square and disappears, while \(3\cdot23=69\) survives. For any multiple of 6, the two flanks are twin primes exactly when \(d(r)=3(r^2-1)\) and the class has exactly three prime factors: the two flank factors are larger than one, coprime to each other and to 3. This is a restatement, not a proof of their infinitude.

On the Gaussian rail \(d=1\), the corresponding Pell equation is \(r^2-3s^2=1\), and \(r\) starts \(2,7,26,97,362,\ldots\). At \(r=26\), \(D_r=195^2\). The two positive square-sum witnesses with lengths \((39,13)\) and \((51,25)\) give primitive norm triangles **\((5,12,13)\)** and **\((13,84,85)\)**, respectively. At the earlier \(r=9\) solution the primitive form is \(68^2=67^2+15\cdot3^2\), so the field is instead \(\mathbb Q(\sqrt{-15})\). Same summand rule, different multiplicative geometry.

This supplies a small, precise version of the requested “right definition”: the signed character separates local affine comparison, a squareclass of its rank-two Gram geometry, and the global positive factor placement. It does not claim an absolute arithmetic geometry or a Chan–Pak selector. The closest tournament correspondence is retaining the right continuation data without mistaking a shared clock for the same absolute target.

Run [the executable checks](replay.js).
