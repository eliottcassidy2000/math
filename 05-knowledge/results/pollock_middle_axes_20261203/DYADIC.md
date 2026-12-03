# Seven octahedral numbers at every height of the form \(2^k+1\)

**PROVED.** For every integer \(k\ge0\), \(2^k+1\) is a sum of at most seven positive octahedral numbers \(O(n)=(2n^3+n)/3\). This includes every Fermat number. The construction covers the intermediate range between the finite interval and the asymptotic seven-term theorem, however large the exponent. It requires no primality assumption. For \(k<105\) the existing interval covers the target directly. [Finite seven-term interval](../pollock_ferrers_local_moves_20261203/OGLUE.md)

## Six rows and one singleton

For a scale \(T>0\), centers \(aT,bT,cT\), and one row \(w\), define
\[
 R=\frac{N-O(w)-2\sum_{v\in(a,b,c)}O(vT)}{4T}.
\]
The identity \(O(u+x)+O(u-x)=2O(u)+4ux^2\) supplies all seven indices whenever \(R=ax^2+by^2+cz^2\) and \(0\le R\le T^2\), since the forms below have minimum coefficient one. Discard zero indices. Call a positive integer admissible when its quotient by its largest power of four is not 7 modulo 8. Legendre's three-square theorem applies to every admissible integer.

* The form \((1,1,1)\) represents every admissible \(R\).
* The form \((1,1,2)\) represents \(R\) whenever \(2R\) is admissible. Choose an even coordinate in a three-square representation of \(2R\). Write it as \(2z\), and use the half-sum and half-difference of the two remaining coordinates, which have equal parity.
* For \((1,2,2)\), take two equal-parity coordinates of a three-square representation of \(R\), then take their half-sum and half-difference.
* For \((1,1,4)\), an admissible \(R\not\equiv3\pmod8\) must have an even coordinate in its three-square representation, since three odd squares sum to 3 modulo 8. Halve that coordinate.

For \(k\equiv1\pmod3\), take \(m=2^{(k-4)/3}\), \(T=m\), form \((1,1,2)\), and \(w=1\). Then \(R=2(m^2-1)/3\). For \(4\mid m\), this is positive and below \(m^2\), and \(2R/4=(m^2-1)/3\equiv5\pmod8\).

For \(k\equiv2\pmod3\), take \(m=2^{(k-5)/3}\), \(T=m\), form \((1,2,2)\), and \(w=1+2m\). Then \(R=m^2-2m-2\). For \(4\mid m\), this is positive and below \(m^2\), and is 2 modulo 4.

## A periodic certificate when \(k=3\ell\)

For \(\ell\ge35\), put \(m=2^{\ell-j}\), \(T=tm\) and \(w=1+sm\). With \(S_i=a^i+b^i+c^i\) and \(B=3\cdot2^{3j}-4t^3S_3-2s^3\), the residual is exactly
\[
 R=\frac{Bm^2-6s^2m-(2tS_1+7s)}{12t}.
\]
The rows below give all needed choices. The last column assigns exponents to one working row. Residues refer to \(\ell\bmod36\).

| Row | \(j\) | \(t\) | Form | \(s\) | Assigned residues |
|---:|---:|---:|:---|---:|:---|
| 1 | 6 | 21 | 1,1,1 | 66 | All multiples of 3 |
| 2 | 3 | 5 | 1,1,1 | 2 | 1,5,13,17,25,29 |
| 3 | 7 | 21 | 1,1,4 | 124 | 2,8,14,20,26,32 |
| 4 | 6 | 39 | 1,1,1 | 14 | 7,19,31 |
| 5 | 6 | 39 | 1,1,1 | 30 | 10,22,34 |
| 6 | 5 | 13 | 1,1,2 | 12 | 11,23,35 |
| 7 | 7 | 63 | 1,1,1 | 94 | 4 |
| 8 | 7 | 73 | 1,1,1 | 86 | 16 |
| 9 | 5 | 9 | 1,1,2 | 32 | 28 |

For every row \(0<B\le12t^3\), so the residual lies below \(T^2\). Its numerator is positive and increasing at \(m=2^{35-j}\), hence at every larger \(m\). The modulus for the numerator is \(4096\cdot12t\). It divides \(2^{35-j}(2^{36}-1)\) for every row, so replacing \(\ell\) by \(\ell+36\) preserves integrality and \(R\bmod4096\). For each assigned representative \(35\le\ell<71\), remove powers of four from the required residue \(R\) or \(2R\) modulo 4096 until its residue modulo 8 decides admissibility. In every assigned case enough bits remain. The checker also verifies the extra congruence for \((1,1,4)\), the positivity margins and the symbolic residual against the original octahedral sum. This is a finite proof of all residue classes, with no extrapolation in the exponent. [Exact integer checker](dyadic_check.py)

Run `python3 -B dyadic_check.py` in this directory. A representation at any specified exponent can be recovered by enumerating the two smaller ternary coordinates and testing the remaining square.

## Two shifted constructions for seven times a cubic power of two plus seven

**PROVED.** Every \(7(2^{3\ell}+1)\) admits a seven-row construction. The following two charts cover the infinite tail without a search over exponents. Put \(Z=2^\ell\). The factor \(Z+1\) of \(Z^3+1\) makes a convenient common scale for all three centers, because the singleton can pass through zero at \(Z=-1\).

For even \(\ell\ge4\), take \(T=w=Z+1\) and form \((1,1,1)\). Then \(R=7Z(Z-7)/12\) is a positive integer smaller than \(T^2\). Since \(Z\equiv1\pmod3\), the odd part of \(R\) is \(7(Z-7)/3\equiv5\pmod8\). The valuation \(\ell-2\) is even, giving admissibility.

For odd \(\ell\ge7\), put \(T=2(Z+1)/3\), \(w=(Z+1)/3\), and take form \((1,2,2)\). This gives
\[
 R=\frac{7(Z^2-79Z-8)}{72}.
\]
The polynomial in parentheses is congruent to \((Z+1)^2\pmod9\). Thus \(9\) divides it, and \(8\) also divides it. For \(Z\ge128\) the residual is positive and smaller than \(T^2\). Reducing the expression after dividing by eight gives \(R\equiv1\pmod8\). The earlier finite seven-term interval absorbs the small exponents in both charts.

More generally, on writing \(k=3\ell+d\), the modeled height is \(7(2^dZ^3+1)\). The rational points \((Z,w)=(-1,0),(-9/8,-21/8),(2,7)\) solve \(O(w)=7(2^dZ^3+1)\) for \(d=0,1,2\), respectively, by substitution. For any affine singleton through such a point, the cubic residual has the corresponding rational linear factor. That explains why normalizing the paired centers by the same factor leaves just a quadratic. The two explicit charts above establish all \(d=0\) instances by this mechanism.
