# Complete Pell clock for the shrinking half-resonance window

The [half-phase blank dichotomy](https://github.com/eliottcassidy2000/math/blob/49ece09be2cf7cd2715056e59a6febf691538b3f/research/artin-resonance-half-phase-pell-blank-dichotomy.md) uses a fixed Pell norm near θ={√2N}=1/2. The whole bounded window has a discrete set of possible scaled phases. Write δ_N=N(θ−1/2). Its finite accumulation points are exactly
$
-\frac{d}{8\sqrt2} \quad\text{where}\quad d\equiv1\pmod8
\quad\text{and every prime }p\equiv3,5\pmod8\text{ divides }|d|\text{ to even order}.
$
For a fixed such d, the number of cutoffs N≤X on its branch is
$
\frac{\log X}{\log(3+2\sqrt2)}\prod_{p\mid |d|,\ p\equiv1,7\ (8)}(v_p(|d|)+1)+O_d(1).
$
There are no other clocks in a bounded scaled half-phase window. For example the closest asymptotic approach below 1/2 uses d=1, whereas the closest above uses d=−7, seven times farther away on this scale. The candidate d=−15 is absent, so the next above-side branch is d=−23. This counts cutoffs and does not itself optimize the blank count at equality.

## Readout and exact branch condition

For bounded δ_N put J=2 floor(√2 N)+1. It is odd and
  d=J²−8N²,   δ_N=−d N/[2(J+2√2N)].
Thus d stays in a finite set of integers when δ_N is bounded, and every convergent subsequence with fixed norm tends to the claimed value. In fact for any fixed d the approach is one-sided in the scaled variable:
  δ_N=−d/(8√2)+d²/(256√2 N²)+O_d(N⁻⁴).
This follows by the square-root expansion and concerns the bare resonance phase; a finite response kernel can independently shift a decision boundary.

Use the standard [generalized Pell norm method](https://virtualmath1.stanford.edu/~conrad/154Page/handouts/genpell.pdf) in Z[√2]. The ring is norm-Euclidean: approximate the two rational coordinates of a quotient by nearest integers, giving an error norm at most 1/2 in absolute value. Odd primes are inert for (2|p)=−1 and split otherwise. Inert primes therefore contribute even norm valuations. Conversely choose the inert prime powers and, for each split prime, an arbitrary allocation of its exponent between the two conjugate prime ideals. All ideals are principal, and the norm sign can be adjusted by 1+√2 of norm −1. The congruence d≡1 mod 8 forces J odd and the √2 coefficient even, by checking squares mod 8. Hence an element of norm d has the form J+2N√2. Choose it positive and multiply by powers of 3+2√2. Its conjugate tends to zero, J and N eventually become positive, and J is eventually the named odd half-index from the formula above. This proves sufficiency.

## Count without merging conjugate marks

For each admissible norm there is one branch per ideal of the chosen norm and sign-adjusted generator: on positive generators with that sign fixed, the norm-one units are exactly powers of 3+2√2. The number of ideals is the product displayed in the theorem (the inert exponents are prescribed). Distinct ideals cannot give the same large cutoff for fixed d, since J is then the uniquely named odd half-index. On each branch N grows geometrically with ratio 3+2√2, giving the logarithmic count and the O_d(1) endpoint error. This is directly parallel to the [marked Collatz Pell relay](https://github.com/eliottcassidy2000/math/blob/e3aa73b1296f3c846ab30f554b7278a3041a10da/research/ramanujan-collatz-84-square-shadow-linked-reflection-quotient.md): keep the integer orbit and the sign of the mark separate from a coarse phase density.
