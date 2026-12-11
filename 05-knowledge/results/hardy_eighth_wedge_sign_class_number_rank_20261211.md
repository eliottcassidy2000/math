# The sign tile of the eighth wedge: a class-number determinant and the even rank loss

This concerns the actual **binary negative-residue tile** in the [signed multiplication wedge](paired_tilings_multiplication_wedge_20261209/README.md), not a union of exact-product masks or a Collatz orbit. On the unit portion, the arithmetic triangle determines a whole symmetric matrix. Its rational rank is a character-visibility test. At prime modulus, a single binary minor reads the parity of a cyclotomic relative class number.

Let M>2 and let C be the units strictly between 0 and M/2. It represents the pairs {u,−u}. Put
```
G[a,b] = 1 if the centered representative of ab is negative, else 0.
```
Let G₀ delete index 1 from both axes. (The deleted row and column of G are zero.) Let S=J−2G. Subtracting the first row and column integrally gives S equivalent to 1⊕(−2G₀), so rank G=rank S−1 over Q. In particular the binary arithmetic sign tile is a different object from S mod 2, which is the all-ones matrix.

## Character rank

The odd functions on the unit group form a space with one coordinate per opposite pair. Replacing columns by inverse representatives, and flipping their signs where needed, makes S the odd convolution by the centered sign ε. For each odd character χ (χ(−1)=−1), the eigenvalue, up to conjugation from the convolution convention, is
```
s_χ = Σ_(a∈C) χ(a).
```
Indeed extending the sum over both sides doubles it because both factors change sign. Thus rank S is the number of nonzero s_χ, counted individually.

Write U_χ=Σ_(1≤a<M) aχ(a), extending the character by zero at nonunits.
* **M odd:** the change of variable 2a mod M gives χ(2)^(-1)U_χ=2U_χ+M s_χ. Thus s_χ=(χ(2)^(-1)−2)U_χ/M; the first factor is never zero.
* **M=2N, N odd:** odd lifting of a unit gives ε_(2N)(a)=−ε_N(2^(-1)a mod N), so S at 2N is a signed row/column permutation of S at N. In particular the two binary sign tiles have the same rational rank, and the same absolute trimmed determinant.
* **4 divides M:** the multiplicative involution κ=1+M/2 sends a to a+M/2 because all units are odd. It flips the sign. Therefore s_χ=0 if χ(κ)=+1; when χ(κ)=−1, pairing a and a+M/2 gives U_χ=−(M/2)s_χ. The missing dimensions come from a genuine additional involution; they are not an even-tie effect because no unit product is at the tie.

For an odd character induced by χ* of conductor f, inclusion-exclusion over primes q dividing M but not f gives
```
U_χ/M = (U_χ*/f) ∏_(q|M, q∤f)(1−χ*(q)).
```
Indeed on a progression of multiples of d coprime to f the χ*-sum over one f-period is zero, and the weighted sums simply repeat with the factor χ*(d). The primitive odd term is nonzero by the Dirichlet functional equation and nonvanishing at 1. This is the same Bernoulli/Euler-factor ingredient in [Kučera's determinant treatment, Lemma 3](https://resolve.cambridge.org/core/services/aop-cambridge-core/content/view/25BBF103DACD6B51D6AD5F3BAA551E1B/S0027763000007959a.pdf/formulae-for-the-relative-class-number-of-an-imaginary-abelian-field-in-the-form-of-a-determinant.pdf). Together these tests give the rational rank for every M. In particular at M=2^k, k≥3, the sign tile has rank 2^(k−3)−1: half of the odd characters evaluate to −1 on κ, each is primitive at 2, and deleting the trivial row/column comparison removes one dimension from S.

## Prime determinant and binary invertibility

Let p be an odd prime, h=(p−1)/2, o=ord_p(2), and h^− the relative class number of Q(ζ_p) over its maximal real subfield. Then
```
|det G₀| = (h^−/p) · { (2^o−1)^(h/o)       if o is odd,
                        (2^(o/2)+1)^(2h/o) if o is even. }
```
In particular G₀ is invertible over F₂ exactly when h^− is odd.

Proof: the [Carlitz–Olson Maillet determinant as stated by Kučera, §1, (1)](https://resolve.cambridge.org/core/services/aop-cambridge-core/content/view/25BBF103DACD6B51D6AD5F3BAA551E1B/S0027763000007959a.pdf/formulae-for-the-relative-class-number-of-an-imaginary-abelian-field-in-the-form-of-a-determinant.pdf) computes the determinant of the matrix of centered-at-p/2 *linear* residues (not their signs). Its odd-character eigenvalues are U_χ/2, so ∏|U_χ|=2^(h−1)p^(h−1)h^−. Substitute the doubling identity into det S and divide by 2^(h−1) to get det G₀. The remaining product is ∏_(χ odd)|2−χ(2)|. If o is odd, the restricted characters run over all o-th roots, each h/o times. If o is even, 2^(o/2)=−1 in the unit group, and the restrictions run over the roots of X^(o/2)+1, each 2h/o times. The displayed product is odd and p is odd, proving the binary criterion. The determinant is in the classical Maillet/Demjanenko family; the application here is identifying the trimmed sign bit, the extra even involution, and the distinction from the carry channel.

## Exact minor checks

Fraction-free integer elimination on the binary tile gives |det G₀|=1,3,267,4520 at p=7,11,23,29. At M=8,16,32,64,128 its ranks are 0,1,3,7,15. Away from powers of two, sample ranks are 3,4,0,3 at M=15,21,20,40 respectively. The row test for the replay is simply multiply a and b modulo M and compare the ordinary residue to M/2. All checks concern the unit triangle completed by symmetry; admitting nonunit rows is a separate statistic.
