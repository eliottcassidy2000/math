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

## A smaller exact term survives distinctifying: the Gaussian orientation loss

[Gauss's defect theorem](gauss_pollock_gaussian_orientation_defect_20261211.md) gives an exact asymptotic (D(Z)~ C Z/(log Z)^{3/4}) for offsets represented both by x²+4y² and x²+9y² but not by x²+36y². For the aligned (1,4,11)/(1,9,1) banks with the same fixed short center interval and offset cutoff Z≍Y², the number of **distinct shared targets lost** by replacing the common offset set with x²+36y² is asymptotic to
```
                       (# allowed centers) · D(Z).
```
In particular a smaller-order offset defect is not swallowed by collisions with the larger shortcut bank at other centers.

To see this, mark typical Ω on the defect incidences only. Gauss's characterization implies that all defect offsets avoid divisibility by every prime 5 mod 12 and avoid valuation one at primes 7,11 mod 12. So the same progression/factorial-moment proof, with sieve exponent 3/4, discards o(Y³/L^(3/4)) defect incidences. Compare one such defect incidence at one center with any shortcut incidence at a different center. The latter is at least an ordinary sum of two squares and so gives another inert-prime half exponent. In the collision sieve, the two linear values have disjoint root classes outside the nonzero separation determinant. One expression contributes valuation-one exclusions at the inert half and full exclusions at the extra quarter; the other contributes at the inert half. With the half-activation mark the total product exponent is 3/4+1/2+1/2=7/4. Summing the common divisor and the two reduced centers as before yields
```
     weighted defect-versus-shortcut collisions ≪ Y³ L^(−9/4) (log L)^O(1).
```
It suffices to unweight using the defect target's mark, because Ω(6N) is a property of the common integer. Since ((41/20)log 2<3/2), this is o(Y³/L^(3/4)). Defect-versus-defect collisions are no larger by the same argument (the second expression also satisfies the ordinary norm condition). Distinct offsets at the same center never collide. Thus almost every defect incidence gives a distinct target outside the shortcut union, which proves the asymptotic. This concerns the difference of the two **specified aligned banks**, not a full second-term expansion for either bank.
