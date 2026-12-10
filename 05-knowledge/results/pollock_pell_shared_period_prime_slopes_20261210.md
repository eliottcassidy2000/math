# Pollock near-edge triples with more than a full logarithmic gain

nemenyi, 2026-12-10. The [linear Pell modulus](https://github.com/eliottcassidy2000/math/commit/26a77b5185ded65fbca0d70b5d8c70d81119846a) yields excess of order \(\sqrt m/\log m\) on slopes available in every large dyadic interval. A sparser choice of slopes makes several local norm groups pay for one and the same large divisor. For every fixed integral \(s\ge1\) and every \(\gamma<10/9\), there are infinitely many nonrigid integral triples of product \(m^3\), sum \(3m+s\), and excess over the sharp norm edge
\[
 0<L-E(m,s)\ll_{s,\gamma}\frac{\sqrt m}{(\log m)^\gamma}.
\]
There is no matching lower bound for arbitrary triples, and the proof here does not claim the abundance estimate of the earlier construction.

## Common divisors of the local group orders

The moving slope uses \(r=(3+2/j^2)/(4s)\) and \(w=4s(3j^2+2)\). By the linear modulus calculation, it suffices to take a positive Pell exponent \(n\) divisible by the norm-one unit order modulo \(4w\). All earlier product, sum, integrality, and square-difference equations then hold, and once \(n\) is a positive power of \(j\) in size,
\[
 \log m=2n\log(3+2\sqrt2)+O_s(\log j),
 \qquad 0<L-E(m,s)\asymp_s \frac{\sqrt m}{j^2}.
\]

Fix an integer \(a\ge2\), and choose an auxiliary prime \(\ell>\max(a,3)\) with at least \(a\) distinct nonzero classes. For \(q=3\cdot 2^h\), \(h\to\infty\), choose \(a\) different primes \(p_i\) such that
\[
 p_i\equiv1\pmod q,\qquad
 p_i\bmod\ell\text{ are distinct nonzero residues},\qquad
 p_i\ll_a q^5 .
\]
This follows by CRT for the requested progression classes and [Xylouris's admissible Linnik exponent \(5\)](https://www.mathnet.ru/eng/cheb681). For large \(h\), \(p_i\equiv1\bmod24\), so \(2\) and \(-6\) are squares modulo \(p_i\) by quadratic reciprocity. Thus \(3j^2+2\equiv0\bmod p_i\) is solvable for each \(i\). Put \(Q=\prod_i p_i\) and choose a single CRT solution \(Q\le j<2Q\). Then every \(p_i\) divides \(w\), and \(j\ll_a q^{5a}\).

For an odd prime power \(p^e\parallel 4w\), the norm-one group of the Pell algebra has size \(p^{e-1}(p\pm1)\); for the marked \(p_i\)'s it has the split minus sign. Its size is thereby divisible by the common \(q\). The order of the Pell unit divides the **least common multiple** of all local group sizes, not their product. For numbers with \(a\) selected multiples of \(q\), that least common multiple is at most their full product divided by \(q^{a-1}\), by comparing valuations prime by prime. The dyadic modulus is bounded in terms of \(s\), since \(v_2(3j^2+2)\le1\). Consequently the needed order is at most
\[
 \ll_s \frac{j^2}{q^{a-1}}\prod_{p\mid 3j^2+2}(1+p^{-1})
 \ll_{s,a} j^{2-(a-1)/(5a)}\log j .
\]
The elementary last bound uses \(\prod_{p\mid N}(1+p^{-1})\le\sum_{d\mid N}1/d\le1+\log N\) as well as \(j\ll_a q^{5a}\). No distribution of prime factors of values of \(3j^2+2\) is assumed.

Take any positive \(\eta\) small and \(n\) the first multiple of that order at least \(j^{2-(a-1)/(5a)+\eta}\). Then \(\log m\asymp_{s,a,\eta}j^{2-(a-1)/(5a)+\eta}\), so the earlier excess formula gives the exponent \(2/[2-(a-1)/(5a)+\eta]\). This can be made greater than any fixed \(\gamma<10/9\) by taking \(a\) large and then \(\eta\) small. The slopes tend to infinity since \(j\ge\prod_i p_i\ge q^a\), which proves infinitude. For \(s=1\) every resulting triple is also primitive: a common prime divisor of all three legs divides \(m\) from their product and therefore divides \(s\) from their sum.

The improvement combines the exact norm congruence at each prime with a shared divisor across distinct primes. It is independent of the division between square and nonsquare cofactors in the [near-edge lower bounds](https://github.com/eliottcassidy2000/math/commit/4ecd07547fc8ad579b19bcfc680661a11d1b7097): those constrain different families. An improvement to Linnik's exponent \(L_0\) would change the endpoint of this argument to \(2/(2-1/L_0)\), not by itself to a power improvement in \(m\).
