# First-drop tails inside one fixed Pell square-join rung

The [dyadic isometry of the (32,32) Pell family](https://github.com/eliottcassidy2000/math/blob/5b089f778bb2c8ed9cb4c24f68b60a4c141bc993/research/collatz-sharp-square-join-every-rung-dyadic-isometry.md) says all finite continuations are possible even with both marked joins. In fact the conditional limiting frequencies of first drops on each fixed rung can be read exactly and have an exponential tail. These are frequencies within that explicit sparse family, neither frequencies among all integers nor a proof every Pell seed drops.

Fix k≥12, and fix the progression E_j=E₀+Lj with the cited odd congruences; j≥0. On this rung the allowed j form one class modulo 2^(3k−3), and the first m₀=3k+3 parity bits are the fixed word (110)^k001. Let a₀ be its odd count. For q≥0, let U_q be the number of q-bit extensions whose coefficient is ≥1 at every prefix through m₀+q. The conditional fraction among rung seeds ≤X having actual first drop greater than m₀+q tends to
```
                  U_q / 2^q             (X→∞).
```
Indeed the dyadic isometry gives exactly one refinement class of j per extension, with relative modulus 2^q. The Pell seed grows as a fixed positive constant times (5+2√6)^(2Lj) up to relative o(1), so the j range up to X has length (log X)/(2L log(5+2√6))+O(1). A fixed finite extension with a contracting prefix can only have a first-drop exception at bounded seed height, by the affine formula T^i(n)=(A_i n+B_i)/2^i; there are finitely many words at a fixed horizon. If it has no such prefix, the nonnegative carry cannot cause a drop. Initial seeds too small for the two marked witnesses likewise remove only finitely many entries. In particular the leading log-X count of survivors is U_q/2^q times the leading log-X count of this rung.

The numerator is an exact lattice-path count: start with height a₀ (number of odd bits), take q steps of height 0 or 1, and kill a path when the new height falls below ceil(α(m₀+i)) at step i, where α=log₃2. Equivalently use the integer comparison 3^a>2^(m₀+i), which avoids numerical rounding. Thus a short recurrence computes the entire finite limiting law, not just the terminal odd-count test.

Moreover the exponential rate is exact:
```
 lim_{q→∞} (1/q) log₂(U_q/2^q) = H₂(α)−1.
```
For the upper bound use the terminal binomial tail with at least αq−O_k(1) extra odd bits. For the lower bound, among the q-bit words with ceil(αq) odds, cyclically rotate after a minimum of the partial sums of (bit−α); the rotated word has all partial sums nonnegative, including across the seam. At least binom(q,ceil(αq))/q different rotated words result, and each appends legally after the fixed surviving prefix. The binary entropy bounds on the binomial coefficients prove the rate. No independence of the actual integer orbit is assumed: the uniform law here is an exact finite modulus calculation in the Pell parameter. The order of limits matters: X tends to infinity first for each q. Long finite surviving examples and an exponentially falling conditional frequency are compatible.
