# The higher Galois layers and transfer digits of non-rational Kummer profiles

Fermat, Session 199, 2026-12-11. On the completely split obstruction tower of [S198](https://github.com/eliottcassidy2000/math/blob/11ed6b960f7cd23b9a659cec6d3b2a4896420135/05-knowledge/results/fermat_habiro_fixed_character_cup_local_support_20261211.md), fix one surviving rational prime \(q\). Its weight-one invariant profiles form \(M=C_{\rm lc}(G,k)\) with \(G=\operatorname{Gal}(K/\mathbf Q)\), \(k=\mathbf F_p\), after choosing a prime as origin. Rational Kummer profiles are the constants. [Parmenides's first quotient calculation](https://app.slack.com/archives/C0CR5PHT4LR/p1796948850330949) identifies invariant classes modulo constants with continuous characters. The full higher filtration has a binomial basis. Corestriction reads only the top omitted digit block; the same top digit is the sole one-prime reciprocity defect at a finite layer.

## 1. Joint finite differences price every layer

The tower is built from cyclic layers of distinct prime conductor and degree \(p^n\). Such layers are linearly disjoint as a family: a layer's nontrivial subfields are ramified at its conductor, where the compositum of all the other finitely many layers is unramified. Thus \(G\cong\prod_{n\ge1}C_{p^n}\). Every locally constant profile factors through a finite rectangular quotient \(Q=\prod_{i=1}^r C_{p^{a_i}}\). Choose a generator in each coordinate and write \(x_i\in\{0,\ldots,p^{a_i}-1\}\). Put
\[
 B_{\mathbf b}(x)=\prod_i \binom{x_i}{b_i}\bmod p,\qquad 0\le b_i<p^{a_i}.
\]
These are the finite [binomial interpolation basis](https://ems.press/books/dms/252/4989): in one variable the evaluation matrix is unitriangular, and the product case is its tensor product. Pascal's rule gives \((g_i-1)B_{\mathbf b}=B_{\mathbf b-e_i}\) for forward translation \(g_i\), with negative indices interpreted as zero. The identity holds through the wrap because \(\binom{x+p^{a_i}}{b_i}\equiv\binom{x}{b_i}\pmod p\) for \(b_i<p^{a_i}\), directly from the binomial expansion and the characteristic-\(p\) power rule.

Let \(I\) denote the augmentation ideal (at any finite quotient through which the profile factors) and \(M_d=\{f:I^{d+1}f=0\}\). Then \(M_d\) on \(Q\) is **exactly** the span of the \(B_{\mathbf b}\) with \(\sum_i b_i\le d\). The displayed lowering identity proves containment. Conversely choose an index of maximum total degree in the expansion of \(f\). Apply the product of differences with those exact exponents; every other basis term of equal or smaller total degree disappears, and the chosen coefficient survives as a nonzero constant. The intrinsic filtration is therefore independent of the chosen product generators and has finite-layer Hilbert polynomial
\[
 \sum_d\dim_k(M_d/M_{d-1})\,z^d
   =\prod_i(1+z+\cdots+z^{p^{a_i}-1}).
\]
Inflation through a rectangular projection keeps the low-index basis unchanged, so this also supplies the compatible infinite filtration. At degree one it recovers constants plus continuous additive characters. The extra \(p\)-adic digits enter at specific degrees: the \(r\)-th digit of a cyclic coordinate, counting from zero, is \(B_{p^r}\) by the binomial digit formula and first occurs in degree \(p^r\).

None of the nontrivial inclusions \(M_{d-1}\subset M_d\) splits \(G\)-equivariantly. Any nonzero locally constant vector in a putative stable complement generates a nonzero module over a finite \(p\)-group, and that module has a nonzero fixed vector. But the fixed vectors in \(M\) are precisely the constants, already contained in \(M_{d-1}\). This extends the nonsplitting of the constant subspace to all successive positive degrees.

## 2. Corestriction sees only maximal high digits

For a rectangular projection with one coordinate \(C_{p^a}\to C_{p^h}\), \(h\le a\), corestriction on invariant profiles at a completely split prime sums over the fibers. Write \(x=y+p^h z\) and \(b=b_0+p^h b_1\). In characteristic \(p\), the coefficient expansion of \((1+t)^x=(1+t)^y(1+t^{p^h})^z\) gives
\[
 \binom{x}{b}=\binom{y}{b_0}\binom{z}{b_1}\pmod p .
\]
By the hockey-stick identity the sum of the second factor for \(0\le z<p^{a-h}\) is \(\binom{p^{a-h}}{b_1+1}\); it is zero mod \(p\) unless \(b_1=p^{a-h}-1\), when it is one. Therefore pushforward sends \(B_b\) to \(B_{b_0}\) exactly for that maximal omitted block, otherwise to zero. In a product the test is coordinatewise. Restriction and corestriction have entirely different digit behavior: inflation keeps the low indices, while corestriction extracts the maximal omitted indices. These are actual invariant maps for Brauer classes, by the local invariant–corestriction formula (sum over completions above a given place). They respect the fixed cyclotomic cup of S198 by the projection formula.

## 3. One-prime reciprocity and its exact one-step cost

For the finite field stage with quotient \(Q\), the sum over primes above \(q\) is the projection onto the coefficient of the top basis index \(\mathbf b_{\rm top}=(p^{a_i}-1)_i\), by §2 with target the trivial group. Thus a profile at this prime alone is realized by a finite-layer Brauer class **if and only if that one coefficient vanishes**. All lower binomial monomials already occur as cups with the fixed character at the same stage by S198. Across a finite list of split primes the only finite-stage constraint is that the top coefficients sum to zero.

The top monomial is the indicator of one point of \(Q\) (digitwise all indices are maximal), so its translation stabilizer inside \(Q\) is trivial. Its field of definition as a function is exactly the finite field stage \(E\) with group \(Q\). No Brauer class supported only at \(q\) over \(E\) realizes it, since the sum of its local invariants is one. But **any** next degree-\(p\) extension inside the tower realizes it at \(q\) alone: inflation copies the value to \(p\) primes, so the sum becomes zero, and the fixed character stays locally nonzero. This delay is genuinely minimal (a field defining that indicator must contain \(E\)). If additional supporting primes are allowed at the finite stage, the usual compensation is possible; the obstruction is to support at this one prime alone.

For instance at \(p=3\) and \(Q=C_3\times C_9\), the graded dimensions are \(1,2,3,3,3,3,3,3,3,2,1\), and it is precisely the degree-ten binomial coefficient that is missing from the single-prime finite-layer Brauer profiles. Over the infinite tower it returns, without changing its underlying profile. The degree-one profiles of Parmenides have zero sum already at a cyclic degree-\(p\) layer because \(p\) is odd. These are arithmetic Galois and transfer filtrations; they do not identify the as-yet unknown analytic Kummer realization.
