# Genuine arbitrary-arity exponent drops for the dyadic Habiro comparison

[Gauss's independent-label local–global theorem](https://github.com/eliottcassidy2000/math/commit/9232a8fc13f889884cbb7cca0f375a806b1a7cc5) and [the local equality test](habiro_local_quadratic_port_covariance_and_secant_threshold_20261210.md) give a family at **every** arity \(r\ge3\): there are \(r\) independent positive rational quadratic comparisons such that the full family has exponent **two**, whereas every nonempty proper subfamily has exponent **three**. Thus no fixed arity of subfamily testing can detect all drops. These are comparisons formed by adjoining finite Artin factors to the actual dyadic Habiro representation-category algebra, not an absolute shtuka construction.

Choose distinct primes \(p_1,\dots,p_r\equiv3\bmod4\). Set
\[
       a_j=t_j\prod_{i\ne j}p_i ,
\]
where the distinct auxiliary primes \(t_j\) are \(1\bmod4\) and disjoint from the \(p_i\). Choose them by CRT and Dirichlet with the following extra properties.

1. At each \(p_i\), require, for \(j\ne i\), that \(t_j\prod_{k\ne i,j}p_k\) be a square residue modulo \(p_i\). Every such choice is possible independently at distinct primes, since each condition just specifies a nonzero residue class for \(t_j\).
2. At 2 choose the first two final labels \(a_1,a_2\) to differ by a nonsquare unit ratio. This is possible because all the base products have the same residue mod 4, and \(t_j\) can be either 1 or 5 mod 8 while staying \(1\bmod4\). The two prescribed choices modulo 8 are independent of the odd-prime residue choices.

The labels are independent in \(\mathbf Q^\times/\mathbf Q^{\times2}\) because the prime \(t_j\) appears only in \(a_j\). If a proper subfamily omits \(i\), all its labels have the **same** local class of the uniformizer \(p_i\), by the unit-residue prescriptions. Its self-cup is nonzero because \(p_i\equiv3\bmod4\), so its square survives; all positive labels cover the real place, giving exponent exactly three.

For the whole family, at each \(p_i\) label \(i\) has even valuation and the others have odd valuation, so the common local obstruction cannot occur. At each \(t_j\) precisely one label has odd valuation, again excluding a common local class. At every other odd prime all labels are units; common nonsplit classes there are unramified and have square zero. At 2 the chosen first two classes differ, and at infinity every label is positive. There is therefore no local square obstruction. Since the entire family is independent and of size at least three, the cited localization-kernel theorem gives a zero global square. The first power is nonzero as every finite orbit has even size and the original analytic factor does not split its unit. This proves exponent two.

An explicit three-factor setup is
\[
 (p_1,p_2,p_3)=(3,7,43),\qquad (a_1,a_2,a_3)=(301,129,273).
\]
This setup can use a common auxiliary prime only in the third label: \(a_1=7\cdot43,\ a_2=3\cdot43,\ a_3=3\cdot7\cdot13\). Independence still holds because \(13\) occurs only in \(a_3\) and the first two labels are distinct nonzero classes. The pair surviving at 3 is \((129,273)\), at 7 it is \((301,273)\), and at 43 it is \((301,129)\). In each pair the unit-part ratio is square at the indicated prime (the common local class need not be that of the bare uniformizer, only odd valuation). At 2 the first two labels are 5 and 1 mod 8, respectively, so the whole family has no common local square obstruction.
