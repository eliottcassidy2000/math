# One exact rational probe separates the Smith multiset below a sharp rank

The [prescribed-alias construction](https://github.com/eliottcassidy2000/math/blob/bb157331bd5d58e89847426012745521da5121e8/research/marked-smith-clocks-prescribed-positive-aliases-across-primes.md) shows that algebraic parameters can hide Smith-clock differences when rank is allowed to grow. At fixed rank there is an exact converse that only uses nonnegative integral multiplicities.

**Theorem.** For relatively prime positive integers a,b with a≠b, evaluation of the full generating function at z=a/b distinguishes all multisets of n integer Smith exponents if and only if n<a+b. Thus for any n, a known-rank exact rational read can be chosen very close to 1: for example choose consecutive a,b with a+b>n. This theorem is for abstract spectra at a fixed queried phase, not for recovering a marked order or proving a source spectrum actually occurs.

**Proof.** Subtract the generating functions of two distinct spectra and clear any negative powers by a common monomial, obtaining nonzero P∈ℤ[x] with P(1)=0. Its positive coefficient mass (the sum of positive coefficients) is at most n. If P(a/b)=0, the primitive polynomial bx−a divides P in ℤ[x] by Gauss's lemma. Write P=(bx−a)Q and note Q(1)=0 since b−a≠0. Put q_i=[x^i]Q and extend q by zero. The first negative q_i gives bq_(i−1)−a q_i≥a. The position immediately after the last positive q_j gives bq_j−a q_(j+1)≥b. If those positions coincide, the one coefficient is at least a+b. Otherwise positive coefficient mass is at least their sum a+b. This contradicts n<a+b.

For sharpness, (bx−a)(x−1)=bx²−(a+b)x+a compares the n=a+b spectra consisting respectively of a zeros and b twos, and a+b ones. They agree at a/b, and adding the same exponents to both gives every larger n. Taking a common shift makes all exponents positive if needed.

For integer exponents between 0 and E, any nonzero difference read at a/b has absolute value at least b^(−E) by clearing denominators. But this is an exact-read statement; a parameter arbitrarily near 1 does not make the needed numerical precision cheap. Also, a spectrum comparison and a comparison of named basis marks are different observations.

The proof keeps signs until accounting for transitions, in the spirit of the archive's [marked log-cycle ideals](https://github.com/eliottcassidy2000/math/commit/61910b6f746f9340f07495ee7c5e9a3039ba173d) and [marked-lattice register](https://github.com/eliottcassidy2000/abstract-structures/blob/main/concepts/marked-integral-lattice/README.md).
