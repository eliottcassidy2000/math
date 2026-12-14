# First Type II hits without multiplying every row modulus

Fix the integer numerator m≥4. Use only rows Y≤K where q=mY−1 is prime. Write C_q for the number of distinct unsigned divisor residues of Y² modulo q; the Type II hit residues of p are their images under multiplication by −1/Y. If p>mK² all such residues give actual ordered Type II witnesses. Let P_m(K) be the Haar-unit miss product from [Riemann's first-hit law](https://github.com/eliottcassidy2000/each-problem/blob/2770f9ca4932ea5a9400e5d7c16f3c7e90f78b0e/erdos-242/prime-modulus-first-type-ii-hit-law.md).

**Two-sided transfer.** For K→∞ and `log(2K) = O_m((log log X)^(1/3))`, the fraction of primes X<p≤2X that miss the bank is `(1+o(1)) P_m(K)`. In particular this is a relative, not an additive, approximation, well beyond the window where the full CRT modulus is polylogarithmic.

**One-sided transfer.** For a sufficiently small positive c_m and `log(2K) ≤ c_m (log X)^(1/3)`, the fraction of primes missing the bank is at most
```
O_m( log X · exp(−c'_m log²(2K)) + X^(−1/2) log X ).
```
At `K=floor(exp(c_m/2 · (log X)^(1/3)))`, this is `exp(−Ω_m((log X)^(2/3)))`. This saving is for a *specified restricted witness bank and short denominator*, not an improvement to unrestricted exceptional-set exponents and not a guarantee for every prime. [Pomerance–Weingartner's primary paper](https://math.dartmouth.edu/~carlp/ESS-ExceptionsV9.pdf) describes the classical Vaughan exponent for unrestricted exceptional sets.

## 1. The truncation needs only O(log² K) simultaneous reads

In the Haar-unit model the distinct q are independent, each with hit probability s_q=C_q/(q−1)≤1/2. Riemann's dyadic estimate gives μ=∑s_q≈_m log²(2K) and e^(−2μ)≤P_m(K)≤e^(−μ). For the uniform *integer* model use s'_q=C_q/q, independent for the same CRT reason; μ'=∑s'_q≈_m log²(2K) since s_q/2≤s'_q≤s_q.

For either model, let e_j be the sum of products over j different hit probabilities. Then e_j≤μ^j/j! in the unit model, and the same with μ′ for integers. Take r to be the smallest even integer ≥10(μ+1). Consecutive Bonferroni sums through r−1 and r sandwich the miss product, with gap at most
```
e_r ≤ (e μ/r)^r = exp(−Ω(μ)) = o(exp(−2μ)).
```
The inequality also bounds the integer-model gap by o(exp(−2μ′)). In particular, even an exponentially small miss product does not require the full product modulus as long as the low-order intersections can be measured accurately.

Every intersection in these two sums uses a modulus d≤(mK)^r. It consists of at most d unit classes. Summing the number of classes over all intersection terms is at most
```
∑_(j≤r) (mK)^(2j) ≤ (r+1)(mK)^(2r)
  = exp(O_m(log³(2K))).
```
No class cancellation or average progression error is required for this bound.

## 2. Relative transfer to primes

When log(2K)≤A_m (log log X)^(1/3) for fixed A_m, both the largest intersection modulus and the total class count above are bounded by a fixed power of log X. The [Siegel–Walfisz prime number theorem in small progressions](https://annals.math.princeton.edu/wp-content/uploads/annals-v161-n3-p11.pdf#page=7) shows each intersection has normalized count equal to its independent-model probability, with per-class additive error smaller than any fixed negative power of log X; the denominator may be taken to be the actual prime count in (X,2X]. After summing all classes this is still O_{m,A_m,D}((log X)^(-D)) for any D. Since P_m(K)≥exp(−O_m((log log X)^(2/3))), the arithmetic error and Bonferroni gap are both o(P_m(K)). The two consecutive sums bracket the actual prime miss event as well. Our cutoff is far below the ordering constraint p>mK².

## 3. Upper bound deeper into the prime range

For integers in (X,2X], every CRT class contributes its uniform prediction times X with absolute error O(1), even if d grows. Consequently the fraction of integers missing the same residue tests is at most exp(−μ′)+o(exp(−2μ′))+O(X^(-1) exp(O_m(log³(2K)))). Choose c_m small so the last error is O(X^(-1/2)). Every prime missing the bank belongs to this integer set. Dividing by the number of primes instead of the number of integers costs O(log X), which proves the claimed one-sided estimate. No lower bound on prime misses follows by this integer majorant.

**Atlas dictionary.** The [finite CRT gluing card](https://github.com/eliottcassidy2000/abstract-structures/blob/d9ae29c02506b5200ada915b6e40664e79323ac0/abstract-concepts/finite-rational-menu-crt-gluing.md) compares chart labels by their local overlaps. Here the row moduli are coprime, so overlaps are exact at each order. The [graded resolution warning](https://github.com/eliottcassidy2000/abstract-structures/blob/b92851543b1c57e42be22d18d629f26292fa77aa/abstract-concepts/graded-count-transfer-and-discrepancy-resolution.md) then says how many such grades are necessary: stop when the next elementary symmetric term is below the rare miss probability itself, not merely when it is small in absolute terms.

## Weighted Bombieri–Vinogradov improves the two-sided window

The relative transfer holds for every fixed A>0 in the larger range
```
log(2K) ≤ A sqrt(log log X / log log log X),     K→∞.
```
Keep the same r. Each squarefree product d encodes one subset of row primes and R_d=∏_(q|d)C_q hit classes. Let E(d) be the maximum individual-class prime-count error in (X,2X], with main term (li(2X)−li(X))/φ(d). All used moduli are exp(O_m(log³(2K)))=X^o(1). [Bombieri–Vinogradov](https://www.cambridge.org/core/journals/mathematika/article/abs/on-the-large-sieve/4AE92826645F6F3393D30AF0D2767346) gives ∑ E(d)≪_D X/(log X)^D for every fixed D, while Brun–Titchmarsh gives E(d)≪X/φ(d) on this range. Cauchy–Schwarz gives
```
∑ R_d E(d) ≤ (∑ E(d))^(1/2) · (∑ R_d² E(d))^(1/2),
∑ R_d² E(d) ≪ X ∑_(j≤r) (1/j!) (∑_q C_q²/(q−1))^j.
```
For Y a prime power, τ(Y²)≤τ_3(Y) and τ_3(Y)²≤τ_9(Y); for the second inequality, each pair of ordered three-part exponent lists are the margins of some 3×3 nonnegative integer array, and different margins cannot share that array. Multiplicativity gives C_q²≤τ_9(Y). Sum even over all Y≤K and use the nine harmonic factors to obtain ∑ C_q²/(q−1)≪_m log^9(2K). The entire truncated j-sum is therefore exp(O_m(log²(2K) log log(3K))), at most a fixed power of log X in the displayed range. Choose D sufficiently large; after dividing by the number of primes, the arithmetic error is smaller than any specified negative power of log X. The independent miss product is at least exp(−O_m(log²(2K))), much larger than that error. Replacing the li normalization by the actual count multiplies the model main term only by 1+o(1), after the arithmetic error has been handled additively.

Averaging by product modulus sees the square moment of the class counts rather than charging each class by the same worst-case discrepancy. The integer-majorant range remains one-sided.
