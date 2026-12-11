# A low-codimension integral Hodge range without joint splitting

Let \(S\) be a connected smooth projective complex surface, and let \(X\to S\) be a product of finitely many smooth Severi–Brauer schemes, of any degrees and Brauer periods. No assumptions on \(\pi_1(S)\), torsion, or the joint splitting index are made.

**Theorem.** At every prime \(p\), the integral Hodge conjecture with \(\mathbb Z_{(p)}\)-coefficients holds on \(X\) in **all codimensions \(d\le p\)**. Thus integral Hodge holds integrally in codimension two, and in codimension \(d\) only primes strictly below \(d\) can contribute to the defect. For higher \(d\ge2\) a coarse annihilator, uniform in the base, degrees, and periods, is
\[
 (d-1)!\cdot\operatorname{lcm}(1,2,\ldots,d).
\]
This is a statement about this family of products over surfaces, not the general integral or rational Hodge conjecture. It is independent of the complementary [joint-index annihilator for a fixed Brauer span](https://github.com/eliottcassidy2000/math/commit/ba142cad6709f3f2574278489b8933315af79b98).

The point is to lift mixed monomials by interpolating Chern classes of **one multidegree at a time**. For \(d=p\), the pure powers have a smaller divisibility requirement and must be removed before interpolating. No common splitting field for the original factors is used.

## 1. The derivative in a Smith basis

Work over \(R=\mathbb Z_{(p)}\). In degree \(d\), represent the fiber restriction of a Hodge class by the unique bounded-exponent integral polynomial in the hyperplane symbols \(x_i\). By the [surface derivative criterion](https://github.com/eliottcassidy2000/math/commit/ba142cad6709f3f2574278489b8933315af79b98) its Brauer-valued derivative vanishes, and classes with zero fiber restriction are algebraic, including torsion. Use this criterion for the canonical representative **in the ordinary polynomial ring**, before changing variables. We will construct algebraic lifts of an ordinary polynomial and then restrict to the truncated fiber ring; we do not need a change-of-basis automorphism of that truncated ring.

Let \(\alpha'_i\) be the images of a Smith basis \(y_i\) of the multidegree lattice, under its map to the finite \(p\)-primary Brauer span. Choose the \(y_i\) as integral linear forms after clearing unit denominators. The nonzero \(\alpha'_i\) are independent cyclic generators of orders \(p^{e_i}\), and put \(e_i=0\) for a zero image. For \(\mathbf k\) of degree \(d\), the required coefficient on \(y^{\mathbf k}\) is divisible by exactly the condition
\[
 p^{j(\mathbf k)},\qquad 
 j(\mathbf k)=\max_{i:k_i>0}\max(0,e_i-v_p(k_i)).
\]
Indeed for each output multi-index, the contributions along independent cyclic generators of the Brauer span must vanish separately. It suffices to realize this multiple of each monomial.

## 2. The algebraic Chern source

Let \(L=\sum t_i y_i\) be an integral multidegree whose \(p\)-primary Brauer obstruction has order dividing \(p^e\). Over the complex surface function field \(K=\mathbb C(S)\), kill the prime-to-\(p\) part of its obstruction over an extension of degree prime to \(p\), then use [de Jong's surface period–index theorem](https://arxiv.org/abs/math/0511244) over that extension. The remaining obstruction has index dividing \(p^e\). Opposite twisted descent un-twists the geometric line bundle of multidegree \(L\) after tensoring with an oppositely twisted vector space of dimension its index, and direct sums give any rank \(P\) divisible by \(p^e\). The vector bundle on the generic product has geometric restriction \(\mathcal O(L)^{\oplus P}\). Concretely the scalar projective descent cocycle for \(\mathcal O(L)\) is cancelled by that of the opposite division representative; this is the same single-multidegree source used in the earlier joint-index method. Transfer divides by the prime-to-\(p\) extension degree in \(R\), and closure gives an algebraic class on \(X\) with fiber term
\[
 \binom Pd L^d.
\]
For \(e=0\) this in particular gives a fiber divisor of degree \(L\) over \(R\), whose powers have algebraic lifts.

## 3. Degrees \(d\le p\)

Assume first \(d<p\). All positive exponents are prime to \(p\), so \(j(\mathbf k)=e=\max_{k_i>0}e_i\). Use only variables involved in the monomial. If \(e=0\) they are already algebraic divisors over \(R\). Otherwise take \(P=p^e\); \(\binom{P}{d}/p^e\) is a \(p\)-unit. Interpolate \(L^d\) with \(t_i\) in \(0,\ldots,d\): the Vandermonde matrices are invertible over \(R\), as their pair differences are smaller than \(p\). Each multinomial coefficient of degree \(d\) is also a unit. So the cycles just constructed give \(p^e y^{\mathbf k}\) in the fiber lattice.

For \(d=p\), the pure term \(y_i^p\) requires only \(p^{\max(0,e_i-1)}\). If \(e_i\ge1\), this follows directly from \(c_p\) on the rank \(p^{e_i}\) bundle of that multidegree, since \(v_p\binom{p^{e_i}}p=e_i-1\); the inactive case again uses a divisor. For a mixed monomial of degree \(p\), all positive exponents are smaller than \(p\), so the required coefficient is \(p^e\) with \(e=\max_{k_i>0}e_i\). For \(e\ge1\) use \(P=p^e\) and subtract the pure powers from the Chern class by the preceding pure realizations:
\[
 \binom{p^e}p\left(L^p-\sum_i t_i^p y_i^p\right).
\]
After division by the unit part of the binomial, this is \(p^e\) times a polynomial in which every mixed multinomial coefficient divided by \(p\) is a unit. Its parameter degrees in each \(t_i\) are at most \(p-1\), so now interpolate exactly on \(0,\ldots,p-1\) in each variable. This produces the required coefficient, even where the original fiber relation makes some \(x_i^p\) vanish. If \(e=0\), multiply divisor lifts as before. This finishes the \(p\)-local theorem via the algebraic zero-fiber layer. The defect group is finitely generated (and all rational classes in it vanish by rational Leray–Hirsch), so the local conclusions give the claimed global codimension-two and prime-support statements.

## 4. A degree-only bound in the unresolved range

For a monomial of degree \(d\), if \(j(\mathbf k)=0\), each \(k_i\) with \(e_i>0\) is divisible by \(p^{e_i}\). The top Chern class of the bundle of rank \(p^{e_i}\) and multidegree \(y_i\) has fiber term \(y_i^{p^{e_i}}\), with coefficient one; products and the inactive divisor lifts realize the monomial. Otherwise choose
\[
 E=\max\big(\max_{k_i>0}e_i,\lceil\log_p d\rceil\big),\qquad P=p^E .
\]
Apply \(k_i\) unit forward differences in each parameter \(t_i\) to the family of Chern sources above, at the origin. The polynomial is homogeneous of degree \(d=\sum k_i\), so only the target monomial survives; the surviving coefficient is \(\binom{P}{d}d!\). Its valuation is \(E+v_p((d-1)!)\), because every integer \(0<i<d\le P\) satisfies \(v_p(P-i)=v_p(i)\). Since \(j(\mathbf k)\ge1\) and \(k_i\le d\), we have \(E-j(\mathbf k)\le\lfloor\log_p d\rfloor\). Thus the excess cost is at most \(v_p((d-1)!)+\lfloor\log_p d\rfloor\). Localize and combine over primes to get the stated annihilator (and omit any locally vacuous primes from it).

The degree cutoff is a proof range, not a minimal counterexample claim: above it the factorial interpolation can lose a \(p\)-digit and the method need not decide algebraicity of the undivided classes. The [joint-index calculation for prime periods](https://github.com/eliottcassidy2000/math/commit/191b7429410a3078cbd02848a4656356ba36ba98) gives a different sufficient condition in all degrees.

## Archive transfer

The Sidon missing-mark discussion suggested looking for a range in which a new independent constraint cannot impose a simultaneous repair cost. The [confluent tournament Vandermonde](https://github.com/eliottcassidy2000/math/blob/main/04-computation/confluent_transitivity_vandermonde_boxeph_S203.py) suggested using exactly the interpolation range with invertible differences; the [old Frobenius-digit Hodge calculation](https://github.com/eliottcassidy2000/math/commit/29a9faceae428e7d6a5668613928502656a0e405) suggested keeping the pure \(p\)-powers separate; and the [mixed prime multidegree result](https://github.com/eliottcassidy2000/math/commit/191b7429410a3078cbd02848a4656356ba36ba98) supplies the transfer context. As a finite algebra check, direct modular elimination confirmed full evaluation rank on the mixed degree-\(p\) monomials in 2–4 variables at \(p=2,3,5,7\), including rank 116 at \(p=7\) in four variables; the Vandermonde argument proves it in general.
