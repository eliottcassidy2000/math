# Cycle 85/223 — Collatz ballot words have a provable linear-read barrier

[Note 000018](https://github.com/anthropics/crypto-notes/blob/a9d52cd52f439085d5bcb306a8c318cd258878e9/notes/000018-pke-from-three-xors/README.md) motivates the separate problem of what even arbitrary XOR observations can determine about a Boolean word. This is only a Collatz finite-prefix theorem, no cryptographic construction or claim.

## General increasing-barrier theorem
Let b_0=0 and b_j nondecreasing integers with increments 0 or 1. Define F_t on t bits to be 1 iff every prefix of length j has at least b_j ones. Let l_t be the last index <=t where b_j rises (0 if none). Then:
- exact minimum FIXED linear query count over F2 is l_t;
- any adaptive linear query tree computing F_t has worst depth >=b_t;
- if b_t grows without bound, infinitely many t require the FULL t adaptive queries, even arbitrary XOR forms.

### Proof of adaptive lower bound
Let P_t(X) over F2 be the polynomial enumerating accepted words by total ones, with coefficients reduced modulo 2. The last-symbol extension gives
[
P_t=\operatorname{truncate}_{\deg\ge b_t}[(1+X)P_{t-1}].
]
Only one coefficient can be discarded, at a rise: the old lowest allowed degree b_t-1, and its value is exactly the parity P_t(1) of accepted word count, since the product (1+X)P_{t-1} has even count. At a flat step no coefficient discarded and P_t(1)=0.

Suppose there is no odd count during s+1,...,t. Then the truncations throughout that interval do nothing over F2, and P_t=(1+X)^(t-s)P_s. The smallest nonzero exponent stays constant, <=s, as P_s is nonzero (all-ones word accepted). But P_t has no degrees below b_t. Hence whenever b_t>s there MUST be a time j in (s,t] with odd accepted count. Taking s=b_t-1 proves some such j>=b_t for every positive b_t, and shows infinitely many full count-parity times if the barrier is unbounded.

The algebraic degree of the Boolean truth function F_j is exactly j whenever its number of ones is odd, because its top squarefree coefficient is that parity. A linear decision tree of depth D represents a sum of products of at most D affine linear forms (one leaf indicator per accepting leaf), so algebraic degree is at most D. Moreover F_t restricted by setting all bits after j to one is F_j, because b can grow by at most one per step. Thus the adaptive lower bound transfers to t, and equals full t at every odd count time. This uses only finite Boolean algebra, not a probabilistic orbit approximation.

### Fixed lower and exact count
Bits after l_t are irrelevant (barrier stays constant). Every earlier bit i<=l_t is essential: use an accepted word with exactly b_(l_t) ones including i such that the barrier at l_t is tight. If i<=b_(l_t), put ones in those first b_(l_t) positions. Otherwise replace the last of those ones by i; all earlier barriers before l_t are at most b_(l_t)-1, and all still earlier prefixes before the moved position are unchanged. Flipping i now fails at l_t. Set suffix bits zero.

For a monotone Boolean function, every nonzero translational period is supported only on inessential coordinates: fix all other bits, and compare all-zero versus all-one on the support of the period; values agree, and monotonicity squeezes every intermediate word. Thus the kernel of a fixed read bank can lie only in the inessential-coordinate subspace, requiring rank at least l_t. Reading those l_t actual bits attains it.

## Collatz consequence with a concrete finite-address scope

For shortcut map T(x)=x/2 if x even, (3x+1)/2 if x odd, the first t parity bits form a bijection between residue classes modulo 2^t and binary t-words. Indeed differing starts by 2^t keeps preceding parities and changes the next parity because the difference of their t-th iterates is an odd multiple of 1 after t halvings. Induction gives the full bijection, and every word is realized by arbitrarily large integers.

On a prefix with a_j odd steps, T^j(x)=(3^a_j x+B_j)/2^j, 0<=B_j<=3^j−2^j (all-odd prefix maximizes the carry by direct recurrence). If 3^a_j>=2^j, no drop; if 3^a_j<2^j, their positive integer difference is at least1, so every x>3^t drops at that prefix. Thus for ALL starts x>3^t the exact predicate of no strict descent through t is F_t with b_j=ceil(j log_3 2). No equality ambiguity since 2^j and 3^a_j never agree at positive j.

Consequently deciding this predicate using arbitrary adaptive binary linear reads of its t-bit parity address has worst-case lower bound ceil(t log_3 2), and needs ALL t such reads at infinitely many t. Fixed reads need t or t−1 because the slope exceeds 1/2, so there are no two consecutive nonrise steps. This rules out a uniform sublinear parity-linear observer for precise first-hit survival in this finite-address model. It does not rule out nonlinear arithmetic certificates, nor settle eventual descent.

## Exact replay
Use integers 3^b and 2^t to compute b_t exactly. Reduce P_t to a bitset representing coefficients and update by XOR with its one-position shift, masking degrees below b_t. Through t=2048 there are 557 odd-count times, beginning 1,2,4,7,8,13,15,18,21,23,24,27,29,32,35,37,48; maximum observed gap 19 (not a proof of bounded gaps). Every t has a full-count time >=b_t within its prefix. Independently enumerated truth tables at every t<=16, exact Möbius algebraic degree and all essential coordinates; matched the bounds, with degree e.g. 4 at t5,9 at t10,11 at t12,13 at t13.

## Historical and peer roots
- [September moving-barrier Spitzer ballot / THM-4499](https://github.com/eliottcassidy2000/math/commit/d72161a941a5192bad9791a694edefc3f214036b): retain the count modulo 2 rather than its asymptotic magnitude; the discarded coefficient is a sharp linear-read obstruction.
- [September Sturmian parity vectors and Bernstein residue audit](https://github.com/eliottcassidy2000/math/commit/d411e3cd03eccb2548f64cbc5afd52198d380f61): the exact residue-word bijection ensures no address is omitted, including long climbs.
- [September phase rotation, two-place clock and ballot-thin exits](https://github.com/eliottcassidy2000/math/commit/c647f499b57cd2f7aab98916c2c28bee7faec24e): the moving frontier now certifies that parity-only linear observation cannot compress all exits uniformly.
- [Peer named CRT Helly support orbit and Pruefer sampling](https://github.com/eliottcassidy2000/math/commit/2e7c1553246edbaff522e44f1d0e0a5098d04d58) similarly prices actual marked support rather than coarse counts; our parity count forces the full coordinate degree infinitely often.

Collatz remains open; this is a quantitative limitation of one restricted observer family.
