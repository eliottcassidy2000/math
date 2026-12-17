# The largest guarded palette alphabet has an exact leading constant

The [nine-bit obstruction](gilbreath-guarded-mask-three-read-obstruction-and-modulus-thresholds.md) and the [polylogarithmic prime-shift cover](https://github.com/eliottcassidy2000/math/blob/c751ef3b9e4dc842f81bd74eba0db8daaafca940/research/littlewood-gilbreath-guarded-ratio-log-square-short-prime-cover.md) leave a gap in the number of unrestricted-size reports. Here the **one-report alphabet** can be counted sharply without a factorial overestimate. Use the same M-bit address bank 0≤s≤4M−1. All logarithms are natural.

Let A(M) be the largest number of integer subset-product values in one guarded row. Then
```
log A(M) ~ C · M/log M,
C = (C₁+C₃)/2 ≈ 2.52949,
C_r = 4 Σ_(j≥1) log(1+1/j)/(4(j−1)+r),   r=1,2,3,4.
```
The two odd-factor address families asymptotically attain this capacity. The 2 mod 4 family has smaller constant C₂≈2.05791, and the divisible-by-four family gives C₄≈1.25775. A fixed or adaptive bank recovering every mask therefore requires at least (log 2/C+o(1)) log M ≈0.27403 log M reports, even with no upper bound on the modulus. For fixed banks correcting t lies and e erasures, deletion of 2t+e coordinates gives the same lower bound on the number of remaining reports.

## Why large primes count the alphabet

Within a factor residue class, increasing s by four retains every old factor greater than one and adds the next one, so it suffices to use the last address in each of the four classes. Removing guards cannot enlarge the alphabet, so use all factors. For p>sqrt(4M), no factor contains two such primes or a square of one. If m_p entries are divisible by p, the p-exponent of a subset product ranges from 0 to m_p; these exponents can be assigned *independently* because the corresponding lists of entries are disjoint. This proves
```
Σ_(p>√(4M)) log(1+m_p)
≤ log(number of values)
≤ Σ_(p>√(4M)) log(1+m_p) + O(√M log M).
```
In the upper bound, the small primes have at most O(M) possible exponents each since the full product divides (4M)!. Thus the small-prime residues and multiplicative dependencies cannot change the leading constant. Reduction modulo any q only merges products; a modulus above the full product retains the entire integer alphabet.

## Count exponent levels rather than products

Use log(1+m_p)=Σ_(j=1)^m_p log(1+1/j). If the admissible multipliers for p are r mod 4, with r=4 standing for zero, the condition m_p≥j is exactly that p(4(j−1)+r) is below the top factor. For fixed j the top factor is 4M+O(1). In the even-factor families the residue of p does not matter, and the threshold counts asymptotically 4M/((4(j−1)+r)log M) primes. For odd factors the multiplier residue is 1 or 3 according to p mod 4. The [prime number theorem in arithmetic progressions](https://academic.oup.com/qjmath/article/74/4/1505/7240642) gives each of those prime classes half the total, producing (C₁+C₃)/2. In both cases the p≤sqrt(4M) exclusion is negligible at each fixed level.

To exchange the limit and the sum, use the prime-counting upper bound at the thresholds above sqrt(4M). Their logs are comparable to log M, so after normalization the j-th term is O(j^(-2)), since log(1+1/j)≤1/j. The rest of the levels are empty. This yields the series. Strict convexity of 1/x gives (C₁+C₃)/2>C₂ term by term; C₂>C₄ is immediate. The approximate constants can be obtained from direct sums with an O(1/J) tail after J terms.

For the query bound, a clean decision tree of depth r has at most A(M)^r leaves, regardless of adaptive address or modulus choices. It requires 2^M leaves for the abstract masks, giving the stated constant. This is a sharp alphabet asymptotic, not an assertion that the corresponding decision-tree lower coefficient is achievable or that prime masks realize every input.
