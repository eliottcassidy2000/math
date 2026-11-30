# The free-sign first-gate classification

**PROVED using the classical Weil character-sum bound and a FINITE-EXACT small-prime cutoff.** For odd \(q\ge3\), allow a fresh choice of sign at every accelerated integer step \((3x\pm1)/2^{v_2(3x\pm1)}\). There is a positive odd starting integer whose successive residues traverse a Hamilton path of the first blue gate \(Z_{(q+3)/2}\) if and only if
\[
\boxed{q\text{ is a prime with }\operatorname{ord}_q(2)=q-1,
             \qquad\text{or }q\in\{7,17\}.}
\]
At the two exceptions there are respectively three and two compatible gate paths. Paths are counted by their ordered vertex labels, independently of how many signs or halving valuations realize them. The theorem concerns a finite initial itinerary. The [fixed-sign traversal, composite exclusion, and lifting to positive integers](WALKS.md) supply sufficiency at primitive-root primes and exclude every composite, also with free signs.

## A simultaneous character test on consecutive ascents

Let \(p>5\) be prime with \(H=\langle2\rangle\subsetneq\mathbb F_p^\times\). A step \(y-1\to y\) is allowed precisely when one of
\[
 R_1(y)=\frac{3y-2}{y},\qquad R_2(y)=\frac{3y-4}{y}
\]
belongs to \(H\), for \(y\ne0\). Let \(t=(p-1)/3\) when \(p\equiv1\pmod3\) and \(t=(p+1)/3\) otherwise. It is the unique residue in the board \(0,\ldots,(p+1)/2\) that can precede 0 with either sign. If a path starts at zero, it must ascend throughout. Otherwise it returns from \(t\) to zero. In the gate's decreasing order of increasing interval blocks the last two blocks then have form \([j,t],[0,j-1]\). Thus at most **one** of the ascents indexed by \(y=1,\ldots,t\) can be unusable. This is the directional constraint being tested.

Choose any prime \(\ell\mid [\mathbb F_p^\times:H]\) and let \(K\) be the subgroup of index \(\ell\), which contains \(H\). Fix a multiplicative character \(\chi\) of order \(\ell\). Put \(\alpha=1-1/\ell\). For any interval \(I\) of consecutive residues of length \(L\le p\), let \(N(I)\) be the number of its indices outside \(\{0,2/3,4/3\}\) where both ratios lie outside \(K\). Then
\[
 N(I)\ \ge\ \alpha^2\big[L-3-3(3\sqrt p+3)(2+\log p)\big].
\]
In particular every stretch with at most one forbidden ascent has length at most \(7+3(3\sqrt p+3)(2+\log p)\), uniformly over all proper power-of-two subgroups.

**Proof.** On the complement \(D\) of those three distinct singular indices, use
\[
 1_{z\notin K}=\alpha-\frac1\ell\sum_{i=1}^{\ell-1}\chi^i(z).
\]
Multiply the two indicators. The constant coefficient is \(\alpha^2\), and the sum of absolute values of all other coefficients is \(3\alpha^2\). For \((i,j)\ne(0,0)\), a corresponding nonconstant character factor on \(D\) is \(\chi(F(y))\) where
\[
 F(y)=(3y-2)^i(3y-4)^j y^s,\qquad s\equiv-i-j\pmod\ell,\quad 0\le s<\ell.
\]
It has at most three distinct roots. At least one of the distinct roots \(2/3,4/3\) has exponent nonzero modulo \(\ell\), so \(F\) is not a scalar times an \(\ell\)-th power. For the complete character sum without additive twist the multiplicative Weil bound gives at most \(2\sqrt p\). Twisting by \(e^{2\pi i hy/p}\), \(h\ne0\), the mixed Weil bound gives at most \(3\sqrt p\): the additive polynomial is linear, and the multiplicative order is prime, so the displayed root multiplicity verifies Kummer irreducibility. The linear additive polynomial has a simple pole at infinity and cannot be an Artin–Schreier difference. Removing the three excluded indices changes either estimate by at most three. [Proof of the mixed bound, Theorem 1.1, and the untwisted case, Propositions 3.16–4.1](https://people.math.ethz.ch/~pinkri/Theses/2020-Bachelor-Moritz-Winger.pdf)

The sum of absolute Fourier coefficients of the interval indicator, normalized by \(1/p\), is at most \(2+\log p\). The zero term contributes at most one, while the geometric sum at \(0<|h|\le(p-1)/2\) has magnitude at most \(1/|\sin(\pi h/p)|\le p/(2|h|)\). Fourier inversion bounds each incomplete nonconstant term by \((3\sqrt p+3)(2+\log p)\). Summing with the coefficient weights proves the estimate. The stated run bound follows from \(\alpha\ge1/2\).

For \(p\ge10^6\) we have \(3(3\sqrt p+3)\le10\sqrt p\) and \(10\sqrt p(2+\log p)<p/6\). The latter holds at \(10^6\) and \(\sqrt p/(2+\log p)\) is increasing. Since \(t\ge(p-1)/3\), this gives \(N([1,t])>1\). These primes are all excluded when the subgroup is proper.

## Exact finite interval

The [small-prime certificate](FREE.py) sieves every prime \(5<p<10^6\), factors \(p-1\) by its least-prime-factor table, and finds \(d=\operatorname{ord}_p(2)\) by testing removal of prime factors. For each of the 49,156 proper-subgroup cases, testing both ratios to the exponent \(d\) gives exact subgroup membership. All but two cases have two forbidden ascents; the latest second failure is at \(y=71\), attained at \(p=333791\). The two survivors are 7 and 17, each with no forbidden ascent in this interval. The inherited interval recursion then constructs the path counts 3 and 2. A specific lifted positive integer at 7 is given in the [first-gate note](WALKS.md). Primes 3 and 5 have full order.

**Strict alternation.** Neither alternating schedule works at either extra modulus. For example all three usable paths at 7 require two consecutive equal signs somewhere, as do both at 17. The interval recursion with a prescribed time-parity sign in [WALK.py](WALK.py) checks these five paths. At primitive-root primes above five the single-bit blue selector in [WALKS.md](WALKS.md) supplies a path for either starting phase, and the alternating counts at 3 and 5 are positive. Thus strict alternation has exactly the same admissible moduli as either fixed sign.

~~~sh
python3 -B FREE.py
~~~
