# Optimal prime-factor anchor banks and the cost of chronology

[Euler's nearest earlier partner](https://github.com/eliottcassidy2000/abstract-structures/blob/a278bdb6fcf7136b3393e88535c95d1056bdbd1e/cards/marked-ray-escape/gilbreath-online-anchor-pay-or-clear.md) uses a dense preceding bank. Here is an exact sparse universal baseline: one prime singleton per surviving prime up to the square root is optimal if the bank must work chronologically. If anchors can be set before a sufficiently late corridor, pair products compress that bank by about a third. Proper-gcd certification, not membership in a list of known composites, is the only allowed read in this model.

Fix X and a wheel cutoff y≥2. A target is an odd composite n≤X with no prime divisor ≤y. An anchor is an odd integer 1<a≤X. It certifies n when 1<gcd(a,n)<n. A chronological bank must also have a<n for each certification. Write r_1<r_2<… for primes >y; let m=#{r_i≤sqrt(X)}, and h=#{r_i≤X^(1/3)}.

## Chronological banks: exact optima

The minimum number of anchors for **all** targets is m. The primes up to sqrt(X) give the upper bound. Each square r_i² requires an earlier anchor divisible by r_i. The same anchor cannot meet this requirement for r_i<r_j, since then it contains their product and is larger than r_i². Thus even allowing composite anchors does not save space on the chronological universal target. The prime bank is prefix-optimal at all cutoffs simultaneously.

If the targets are only distinct-prime semiprimes, or all targets with at least two distinct prime factors, the exact answer is instead
```
 k=#{i: r_i r_(i+1)≤X}.
```
To see the lower bound, scan the anchors in increasing order. No anchor can be the **first** occurrence in the bank of two distinct primes >y: their product is a target no later than that anchor, and earlier anchors have neither prime. Hence a bank of size b introduces at most b new rough primes. The introduced primes must meet every pair with product at most X. For b<k at least two of the first b+2 primes are not introduced, and their product is at most r_(b+1)r_(b+2)≤X. Conversely the first k primes meet every such pair and are earlier than the target. Any target with at least two distinct factors has such a pair already dividing it, so the same construction works there without additional anchors. The lower bound only uses semiprimes.

## Without the earlier-than-target constraint: an exact binary-code model

Replace anchors by their squarefree radicals. It preserves every successful proper gcd. For the small primes r_i≤sqrt(X), record each prime's binary incidence vector across the anchors. These vectors must be nonzero (square tests) and pairwise distinct (the product r_i r_j tests whether some anchor contains exactly one of its two primes). Conversely, any such code with the product of the primes in every row ≤X gives a valid bank. Indeed a target with a repeated factor is certified by any row containing a small prime divisor, since that row is squarefree. A squarefree target with two small factors is certified by a row separating them. A squarefree target with only one small factor has a larger one missing from all rows. Thus primes above sqrt(X) can be dropped from the code and anchors, and this equivalence is exact.

Triple each three small primes (p,q,r) into two anchors pq and qr. Their nonzero incidence vectors are distinct and no other block reuses their row coordinates. Use singleton rows for the remaining one or two primes. This gives ceil(2m/3) anchors. The graph is a disjoint union of three-vertex paths, not disjoint matching edges: one isolated pq anchor fails to certify the very label pq, even though it detects each of the two squares.

For a lower bound, restrict to the m−h primes above X^(1/3). Every anchor row has weight at most two there. With B rows at most B vectors can have weight one, while all other vectors need at least two ones. The incidence count is therefore at least 2(m−h)−B and at most 2B. Consequently
```
 ceil(2(m−h)/3) ≤ optimum ≤ ceil(2m/3).
```
The bounds coincide if the wheel has removed every prime up to X^(1/3). For fixed y the usual prime-count estimates give h=o(m), so the offline proper-gcd optimum is asymptotic to two thirds of the chronological optimum. There is also a weighted finite lower bound: for B≤m, at least m−B primes need multiplicity at least two, so
```
 sum_(i≤m) log r_i + sum_(i≤m−B) log r_i ≤ B log X.
```
For example with X=270, y=2, the offline answer is exactly three: anchors 195,55,21 give separate nonzero words for 3,5,7,11,13; two bits cannot hold five nonzero distinct words. The chronological answer is five.

**Parallel refinements.** [Shannon's crossed-triple bank](https://github.com/eliottcassidy2000/math/blob/1d92073f51419f6d5c48ca9ad80ca5b5f2d71b34/research/gilbreath_anchor_bank_cubic_scale_offline_savings_20261214.md) improves the lower-order term of the universal offline upper bound. It does not alter the exact chronological theorem above.

## A genuinely pre-P bank for a late trial corridor

If the targets lie in (P,X] with P>sqrt(X), group the primes with r²<P by threes. Each of the resulting pair products is strictly before P. Store each remaining prime r≤sqrt(X) singly, also before P. Let m_0=#{r>y prime:r²<P}. This supplies a proper-gcd bank of size at most
```
 ceil(2m_0/3) + m−m_0.
```
This is a pre-corridor upper bound, not a universal chronological lower bound on a single late corridor. In the 363589→363611 fixture after the wheel through 13, m_0=m=104, so 70 pre-P anchors cover every possible composite in the corridor, versus 104 prime singletons. This 70 count is an upper bound from retaining distinct words, not the optimum in a late-only corridor. [Euler's pairs](https://github.com/eliottcassidy2000/abstract-structures/blob/f6e015c505701aca7b51b3423926eca3f37ea913/cards/marked-ray-escape/gilbreath-pre-corridor-anchor-collision-matching.md) reduce the count to 52 because all anchors are below every target; [Hadamard](https://github.com/eliottcassidy2000/math/blob/a2cc20e1406b083ea2bcf6fc358487457e2f7dc8/research/gilbreath_pre_corridor_full_prime_bank_exact47_cubic_saving_20261214.md) and [Gauss](https://github.com/eliottcassidy2000/math/blob/cb127265413a006dda34956c7d97425736665579/research/gilbreath_exact_47_prime_cover_and_fano_anchor_codes_20261214.md) prove the exact all-factor covering optimum 47 by allowing triples. These banks can be precompiled and tested by the marked product tree. The exact time obstruction applied to the all-prefix bank therefore does not forbid substantial compression when the query frame is a late marked interval.

Exhaustive minimum-set-cover checks on 546 small (X,y) cases matched the code versus proper-gcd problem and the chronological optimum; 186 distinct-semiprime cases matched their separate exact formula. In 409 cases with h=0 the two-thirds formula was exact. The late-bank rule was directly checked in all 546 cases. This certifies composite labels on demand; it does not show that all earlier unpaid labels really are composite, nor force either an early paid prime or the true binary reserve in Gilbreath.
