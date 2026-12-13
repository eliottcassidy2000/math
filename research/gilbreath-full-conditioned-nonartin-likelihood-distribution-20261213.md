# The full non-Artin likelihood law after Artin screening

Starting points: the [exact two-tail geometry](https://github.com/eliottcassidy2000/math/commit/e49e0edd6fa2bc70a44824a95a5cb80e9ae5b5fc), [conditional shape count](https://github.com/eliottcassidy2000/math/commit/9fb1502555c27efd406ecd8df310460d96282828), [fixed-low-wheel law](https://github.com/eliottcassidy2000/math/commit/c514c39bc65df4c4ed9979ce54762a22d599f110), [growing band through k](https://github.com/eliottcassidy2000/math/commit/dd4aa64740797c02d9f9839f7fb7b24940546d1b), and [tail above k](https://github.com/eliottcassidy2000/abstract-structures/commit/1949da246652c348da60bcbb03657f888da7e42f). Use the same Hooley splitting-field GRH hypothesis. All probabilities are over uniformly sampled *admissible shapes*, not actual prime occurrences.

**Theorem.** After applying the full finite Artin veto, the product of the non-Artin likelihood factors R_p converges in distribution to the independent fixed-wheel product law. No order-of-limits assumption is needed in the non-Artin wheel itself. Its limiting random variable is positive, has mean one and has nonzero finite variance by the [fixed-wheel computation](https://github.com/eliottcassidy2000/math/commit/a7decf4f612e4ee0a4c1bfefe59f5b18da2c419f). This is convergence in distribution, not necessarily convergence of moments of the finite products.

The gap to close is between a fixed W and (log k)^4. Use two overlapping controls: unit symmetrization up to a small power of log k, and high raw moments beyond that. Let w_p=log R_p. Below k we have |w_p|≪1/p and its mean over uniform independent residues is O(1/p²).

## 1. A polylog-modulus unit-symmetrization estimate

Write a=2u−1, b=4u−1+2v. Negative endpoints occur only in a negligible bounded number of slices and can be discarded. Let f be the infinite-wheel survivor indicator, f_k its version sieved only by Artin primes through k (both require odd inputs). There is γ>0 for which the following estimates hold uniformly for every nonprincipal Dirichlet χ of modulus ≤(log k)^C, for each fixed C:
```
max_{x≤2k} |Σ_{n≤x} f_k(n)χ(n)| ≪_C k/(log k)^(δ+γ),
max_{x≤3k²} |Σ_{n≤x} f_k(n)χ(n)| ≪_C k²/(log k)^(δ+γ).
```
Here is a quantitative version of the fixed-wheel argument. By [Halász](https://arxiv.org/abs/1706.03749) the infinite-wheel twist for exp((log k)^a₀)≤x≤3k² is ≪ x/(log x)^(1−δ−o(1)), uniformly in these moduli. The pretentious prime sum is bounded above by the global Artin reciprocal sum plus log|L(1+1/log x+it,χ)| and O(1). The latter logarithm is O_C(log log log k) for |t|≤(log x)^A: split the Dirichlet series at D(|t|+2), use the harmonic bound below, and the bounded periodic character partial sums above. The k-scale estimate now follows by using trivial counts below k/(log k)^B and by noting that changing f to f_k up to 2k adds only O(k/log k) terms. At quadratic scale use the existing one-large-Artin-factor decomposition. For cofactor ≥exp((log k)^a₀), the twisted sum is bounded using Halász and Σ_(k<p≤3k²)1/p=O(1). For smaller cofactors, drop the twists and group by cofactor; the prime upper bound and Σ_{m≤Y} f(m)/m ≪ (log Y)^(1−δ) give a relative saving (log k)^(-(1−a₀)(1−δ)) over the unsigned main scale. Choose a₀ with δ/(1−δ)<a₀<1. Two-large-factor errors are O(k²/log²k), as in the cutoff proof. Choosing γ smaller than all the resulting positive savings gives the display. The same estimates hold with n replaced by n/d and multiples of d counted, for any non-Artin d dividing a polylogarithmic squarefree modulus, because f_k(dm)=f_k(m); one may use the weaker displayed bounds without the factor 1/d.

Take squarefree M composed only of non-Artin primes and of size at most a fixed power of log k. For each fully admissible shape retain gcd(a,M),gcd(b,M) and average its residue classes over independent unit multiplication on the two coordinates. Call this symmetrized law U_M. For a bounded test Ψ on the residue pair its true expectation and its U_M expectation differ by at most
```
O_C(M^4 (log k)^(-γ) ||Ψ||∞).
```
Indeed on each pair of gcd strata expand in unit characters modulo the respective M/d, with coefficients bounded by ||Ψ||∞; the principal-principal term is exactly the symmetrized test. There are at most M^4 terms including the strata. For a nonprincipal terminal character, the displayed uniform quadratic bound applies slice by slice, and there are O(k/(log k)^δ) allowed penultimate edits before any gcd or class restriction. For a principal terminal character but nonprincipal penultimate character, use partial summation with the terminal count as weight. It is the difference of two monotone endpoint prefix counts (a bounded exceptional starting slice is harmless); its total variation is O(k²/(log k)^δ) by the unsigned cutoff bound. The uniform linear twist then yields the required saving. The omitted k+1 test changes O(k²) shapes in total and is negligible on this scale. The normalization is ≍k³/(log k)^(2δ). These bounds also apply to functions of the actual offsets U,V, obtained from a,b by multiplying each by a unit power of 2.

## 2. Fixed-to-small-log band

On the genuine admitted bank, uniformly for a non-Artin prime p up to any small power of log k,
```
Pr(p divides ab) ≪ 1/p.
```
For p|a, there are at most S_k(2k/p) ≪ k/(p log^δ k) allowed a, and at most O(k²/log^δ k) b per a. For p|b, each of the O(k/log^δ k) allowed a has at most B_k(3k²/p) ≪ k²/(p log^δ k) choices. This uses the same unchanged-sieve property at an allowed prime and the two unsigned bounds in the cutoff note.

For distinct p,q≤z=(log k)^β, apply Step 1 to Ψ=w_p w_q with M=pq. Under U_M, unit averaging factors across the clocks after keeping their divisibility states. At p, if both a,b are units the unit mean differs from the full uniform residue mean by O(1/p²), since the omitted probability is O(1/p) and |w_p|≪1/p. If either coordinate is divisible by p its mean is only bounded by O(1/p), but its actual probability is O(1/p). Thus the squared unit-averaged mean at p is O(1/p³) in expectation. Cauchy bounds the contribution of all p≠q above W by O((Σ_{p>W} p^(-3/2))²)=O(1/W); diagonal terms are O(Σp^(-2))=O(1/W). The symmetrization errors sum to ≪z^10/(log k)^γ even with trivial sup bounds. Take β<γ/20. Thus the limsup conditional second moment of this band is O(1/W).

## 3. Small-log to polylog via many marks

Under the unscreened lattice law, center w_p by its exact uniform residue mean for z<p≤(log k)^4. For any fixed positive integer m, expand the 2m-th moment. Each product depends on a modulus at most (log k)^(8m); equidistribution error before screening is O(d/k) as in the middle-band note, so the total error is k^(−1)(log k)^O(m). In the exactly independent version every factor has range O(1/p); the even moment is O_m((Σ_{p>z}p^(−2))^m)=O_m(z^(−m)), for instance by the elementary bounded-variable exponential moment bound. The uniform means removed sum to O(1/z). Now divide the positive moment bound by the accepted proportion ≍(log k)^(-2δ), and take mβ>2δ. This band tends to zero in conditional probability. Using a high moment instead of the second moment is what permits the transition at an arbitrarily small power of log k.

The earlier results remove everything above (log k)^4. Consequently, for any η>0 the conditional probability that the absolute log tail above W exceeds η tends uniformly to zero as W→∞ after a limsup in k, by Step 2 and the just-proved remaining estimates. At fixed W the [finite-dimensional law](https://github.com/eliottcassidy2000/math/commit/c514c39bc65df4c4ed9979ce54762a22d599f110) matches the independent product. The fixed-wheel L² convergence and positivity complete the convergence-in-distribution argument.

This settles the non-Artin portion of the *shape likelihood* under the stated conditional count. It gives no prime-tuple asymptotic and no proof of synchronized cooling on the actual prime wall.
