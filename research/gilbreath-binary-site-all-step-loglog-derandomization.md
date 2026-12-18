# A deterministic binary plateau phase with a single log-log loss

The [binary-site construction](https://github.com/eliottcassidy2000/abstract-structures/blob/9d12c24070e4871a2ddaf1f9ad8a4d94b002af45/abstract-concepts/gilbreath-all-depth-binary-site-plateaus-prime-wheel.md) turns a word satisfying (E−1)^k S=1 over F₂ into an exact positive plateau of depth k−1. The [phase optimization](https://github.com/eliottcassidy2000/math/blob/04b510ac6e6383a0106244a5ce81b7a97425d1c0/research/ramanujan-gilbreath-binary-plateau-optimal-phase-and-logarithmic-wheel-price.md) chooses runs in every odd decimation with a two-log-log loss. We improve that to one log-log and give a deterministic quasipolynomial construction. These are synthetic prime-wheel results, not actual consecutive-prime realizations.

Put P=2^ceil(log₂(k+1)). For all sufficiently large k there is a phase word in which **both** symbols have a cyclic run of length at least
```
l = floor(log₂(k/(64 ln k)))
```
under every odd step modulo P. One such word can be found deterministically in k^(O(log k)) bit operations. The exact [forced-divisor prime-wheel rate](https://github.com/eliottcassidy2000/abstract-structures/blob/4c4de68f4967111587eca54fcbaac3b2b848872d/abstract-concepts/gilbreath-binary-site-prime-wheel-exact-height-divisor.md) is then at most 1/(l+1), and this is also an upper bound for the exponential rate of the **reciprocal density over the full CRT period** by the [density theorem](https://github.com/eliottcassidy2000/abstract-structures/blob/980e9855c6bb682f4941d6d02dc8ca166fcb3e9d/abstract-concepts/gilbreath-binary-site-shift-density-prime-wheel.md), taking N to infinity with the constructed depth fixed. Neither result bounds the least positive admissible shift.

## Declump the run events, not the sites

Pick the first k seed bits uniformly. Each odd decimation is a permutation of the affine solution space: E^a−1=(E−1)(1+E+...+E^(a−1)), and the second factor fixes the constant over F₂. Thus for each step the first k decimated bits are independent and fair, even though different steps are dependent. Fix one symbol b. A counted start is the string (1−b) b^l, whose probability is q=2^(−l−1). Inside an independent block of B=4·2^l bits there are B−l potential starts, so their expectation μ≥1. Two distinct starts at distance ≤l are mutually exclusive: the second predecessor would lie inside the first run. At greater distance their bits are disjoint and the events independent. Consequently the variance of their count is at most μ, and the elementary second-moment inequality gives probability at least μ/(1+μ)≥1/2 of one marked run in a block.

There are floor(k/B) independent blocks in that particular decimated prefix. Hence the failure probability for this symbol and step is at most 2^(−floor(k/B)); the l stated above gives B≤k/(16 ln k). Union bound over the P/2 steps and two symbols gives probability at most 4 k^(1−16 ln 2), tending to zero. The gain over the disjoint length-l test is that a rare run start uses a full block of size O(2^l) to get a constant success probability, rather than O(l 2^l).

## Deterministic replacement for the random phase

For each symbol-step pair let X count all marked starts in its first k bits (no wrap). Let t=2 ceil(512 ln k), an even integer, and use the pessimistic polynomial
```
F_t(X)=sum_(j=0)^t (−1)^j binom(X,j).
```
For nonnegative integer X this is nonnegative, equals 1 at X=0, and at X>0 equals binom(X−1,t). Thus F_t≤1_(X=0)+binom(X,t+1). For any j, the expectation of binom(X,j) is at most (kq)^j/j!: overlapping starts have probability zero, and each disjoint tuple has probability q^j. Equivalently the exact value is binom(k−l−l(j−1),j) q^j with the empty-binomial convention. Since kq<64 ln k, the expected error from the t+1 term is at most (e kq/(t+1))^(t+1), where e in this inequality is Euler's number. The sum of the expectations of F_t over the P symbol-step pairs is therefore <1 for all sufficiently large k.

Expand each binomial in the random indicators as a sum over subsets of starts of size at most t. A conjunction is a system of affine equations in the original k seed bits over F₂, obtained by applying the recurrence and the appropriate decimation. After any seed prefix has been fixed, Gaussian elimination computes its conditional probability exactly (zero, or a power of two). Evaluate the conditional expectation sum for the next bit set to zero and to one, and pick the smaller. This never increases the sum. At the end the sum is a nonnegative integer <1, so every step and symbol has a run. At most P·sum_(j≤t) binom(k,j) terms are processed per bit, each by polynomial-size exact elimination; dyadic probabilities may use common denominator 2^k. This proves the claimed deterministic complexity without any independence assumption after conditioning.

This procedure attacks the plateau phase only. It does not solve Gilbreath's leading prime-2 edge or turn admissible tapes into actual prime runs.
