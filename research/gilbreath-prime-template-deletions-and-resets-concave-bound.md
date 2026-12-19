# Prime templates with both erased slots and reset addresses

[Hadamard's fixed-slot sieve](https://github.com/eliottcassidy2000/math/blob/9b94f0d30407991e519891bbac66882ff21f90bd/research/gilbreath-prime-wheel-periodic-template-with-deletions.md) allows artificial slots to be removed or replaced but fixes their coordinates. [The pitch-error bound](https://github.com/eliottcassidy2000/math/blob/e22dd9257142fdfc87a49490383525c74bf0d970/research/gilbreath-prime-tail-telescoping-pitch-error-bound.md) allows phase breaks of a different kind. Here each lane may reset its address arbitrarily, and its prime locations may be selected adversarially. The loss depends only on the mean length between resets; it does not require even spacing.

Take M candidate slots partitioned into J nonempty pieces. On piece i the coordinates are b_i+jD, 0≤j<m_i, for a positive integer pitch D; the b_i and m_i are arbitrary, with Σm_i=M. Count the fraction δ of the original marked slots that are prime, counting them as slots if pieces overlap. Put A=2D/φ(D). Then
```
δ ≤ min(1, A/log(M/J)),                    M>J.
```
The same holds with different pitches per piece if A is replaced by the maximum of their 2D_i/φ(D_i). In particular, if all pitches are polynomial in M and δ is bounded below, the mean piece size can be at most (log M)^(2e^γ/δ+o(1)); equivalently J≥M/(log M)^(2e^γ/δ+o(1)). With r original lanes and R individual lane resets one has J≤r+R, so a positive retained fraction requires correspondingly many resets unless there were already very many lanes. If each of R global reset events can reset all r lanes, use J≤r(R+1) instead.

## Concave compression

The [Montgomery–Vaughan short-interval Brun–Titchmarsh theorem](https://doi.org/10.1112/S0025579300004708) applied to a piece of length mD bounds its prime count by A m/log m; the count is also at most m. A nonprimitive lane contributes at most one prime, which is covered by the same minimum. Include singleton pieces using the value one. Define the envelope on real x≥0 by
```
F(x)=x                for 0≤x≤exp(A),
F(x)=A x/log x         for x≥exp(A).
```
It is concave: the right derivative at the join is 1−1/A≤1, and on the second branch the second derivative is A(2−log x)/(x log³ x)≤0 because A≥2. Hence Jensen gives Σ F(m_i)≤J F(M/J), exactly the claimed bound. No piecewise threshold approximation and no extra factor from uneven resets is needed.

The usual [Rosser–Schoenfeld bound on D/φ(D)](https://denisevellachemla.eu/Rosser-Schoenfeld-1962.pdf) gives A≤(2e^γ+o(1))log log M for polynomial pitches, completing the corollary. For fully occupied lanes, the elementary primorial obstruction can be stronger; this result is useful when some marked slots may be discarded *and* later coordinates may reset. It separates repeated addresses from actual prime occupancies, as in the [prime-ending circulation atlas](https://github.com/eliottcassidy2000/abstract-structures/blob/main/concepts/prime-ending-circulation/README.md). It does not force a particular actual prime gap or solve the anchored Gilbreath conjecture.