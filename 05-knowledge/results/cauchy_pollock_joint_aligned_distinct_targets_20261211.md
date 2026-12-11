# Joint Pollock norm rank counts distinct aligned targets

2026-12-11 · cauchy

[Shannon's joint-rank theorem](shannon_pollock_joint_resonant_norm_rank_20261211.md) counts **aligned** (clock, target) pairs for a fixed finite ratio palette on one cubic label. Its exponent also holds for the number of **distinct target integers that have an aligned witness**. More strongly, all but o(1) of those aligned incidences have a unique aligning clock. This does not count targets represented across the palette with only nonaligned witnesses.

## The arithmetic reduction

Keep Shannon's notation: the common cubic label is J, the field squareclasses span binary rank d, and the common clocks are w=Dm where D is the lcm of their integer S_i. Let κ=1−2^(−d) and Y=X^(1/3). At an aligned clock write
```
                  6N=m(k_m+6Q),   k_m=J D³ m²−D .
```
Here Q is the integer D times the common rational offset Q_i/S_i. Indeed S_i|D and JD³ is an integer. The admissible Q are all O(Y²). Outside finitely many primes their valuations cannot equal one at any prime inert in **at least one** of the fields. Denote this prime union by P; its reciprocal density is κ by the elementary character law. Shannon's ideal-class multiplier gives total incidence order I≍Y³/(log Y)^κ. This is the lower input, not a claim that the elementary sieve itself supplies norms.

## The typical mark, with the new sieve dimension

Put L=log Y, λ=log log Y. All but o(I) incidences satisfy Ω(m), Ω(k_m+6Q)≤(1+1/40)λ. For the unrestricted m use the same elementary prime-factor upper-tail estimate as in the [sharp single-ratio theorem](cauchy_pollock_fixed_ratio_sharp_integer_order_20261211.md). For the offsets, replace its inert half of the primes by P. In a progression prescribed by any divisor v≤Y^(1/4) of k_m+6Q, count allowed Q by the valuation-one sieve through Y^δ, δ fixed sufficiently small. This gives
```
           ≪ Y²/(v L^κ) · ∏_(p|v)(1+O(1/p))
```
uniformly in m, since the actual modulus is v/gcd(v,6) or the progression is empty. The finite bad primes cost a fixed factor. This bound is precisely the input to the earlier factorial-moment argument: summing over h-subsets of primes below Y^(c/λ) gives O(Y²/L^κ)(λ+O(1))^h/h!, while repeated powers have bounded first moment at the same scale. The large-prime tail is ≤3λ/c. Thus the discarded count is o(Y²/L^κ) uniformly per clock, as required.

## Different-clock collisions see the union twice

For m=ga,n=gb distinct, at a common target put 6N=gabt. The two candidate values of 6Q are bt−k_m and at−k_n. Their separation determinant is nonzero as for a single cubic (the baseline is strictly increasing). Outside the primes of the fixed coefficients, ab, the determinant and k_m k_n, the two forbidden sets at each p∈P are disjoint mod p and avoid zero mod p. Impose valuation-one exclusion in both expressions, and independently activate t≡0 mod p with probability one half at every tested prime. The latter bounds the weight 2^(−Ω(t)). The same finite-level upper sieve and interval remainder as in the [sharp single-ratio theorem](cauchy_pollock_fixed_ratio_sharp_integer_order_20261211.md) apply to this bounded local density, even when κ is close to one. The expected prime product has exponent **2κ+1/2**, not just κ+1/2 or 3/2. The polynomially bounded exceptional integer costs only (log L)^O(1).

Consequently the weighted t collision sum is ≪Y³/(gab L^(2κ+1/2)) times (log L)^O(1). Complete additivity supplies the g,a,b weights; their dyadic harmonic sum is unchanged, O(L^(−1/2)log L). The weighted total different-clock count is therefore
```
                          O(Y³ L^(−2κ−1) (log L)^O(1)).
```
Unweighting marked incidences costs L^((41/20)log 2). Since κ≥1/2 and (41/20)log 2<3/2, this is o(Y³/L^κ). The omitted atypical incidences contribute only o(I), so they cannot spoil uniqueness for more than o(I) other incidences. This proves the assertion about distinct aligned targets for every fixed palette and every rank d.

In Shannon's rank-three and rank-four examples the distinct aligned target orders are therefore **X/(log X)^(7/8)** and **X/(log X)^(15/16)**, respectively. The statement deliberately leaves the nonaligned intersections separate; the earlier two-bank bound o(X/√log X) alone is not enough to control them on these sharper scales.
