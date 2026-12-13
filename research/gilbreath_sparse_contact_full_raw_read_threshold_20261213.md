# The exact point at which every raw wall flag is necessary

**Scope:** the cap-two parity-zero externally prescribed contact model, with the kernel aligned to first arrival and a finite horizon. This is neither a prime-contact sparsity claim nor a proof of Gilbreath.

Start from [the width-nine sparse read problem](https://github.com/eliottcassidy2000/math/blob/d813088267dd7011ade25dd1084348092227c4ed/research/gilbreath_sparse_contact_two_three_probe_density_20261213.md) and the [marked K4 all-width inverse](https://github.com/eliottcassidy2000/abstract-structures/blob/37d2053dff357de76e1c29bc5491c8eb5ec07354/abstract-concepts/gilbreath-four-vertex-all-width-contact-inverse.md). Ramanujan suggested in the research discussion to invert a single omitted flag. Here are the exact compulsory sets, the threshold for full fixed localization, and the optimal adaptive costs with lies above threshold.

## Exact compulsory set and the width-nine jump

Let X,Y be the contact and raw flag polynomials over F2 modulo z^n, n≥1, with Y=(1+z)^(-r) X at width r≥1. All weight bounds refer to X within this finite horizon. For index i, put
```
h_i = #{a : a is a binary submask of r and i+a < n}.
```
Zero contacts and the only tape producing the singleton flag z^i cannot be distinguished if i is omitted: that tape is X=z^i(1+z)^r modulo z^n and has exactly h_i contacts by the binary factorization (1+z)^r=∏_{b set in r}(1+z^(2^b)). This argument applies along the all-zero transcript of an adaptive protocol. Conversely if h_i>k, reading every coordinate other than i detects every nonzero tape of weight at most k; the only other candidate output would be z^i, which violates the promise. Thus the individually indispensable indices are exactly those with h_i≤k. For k≥1, if a_(k+1) is the (k+1)st smallest submask of r (numbered starting at one, with zero first), there are min(n,a_(k+1)) indispensable indices, the last ones. If k is at least the number of submasks, all indices are indispensable. This is an individually necessary set, not a claim that reading just those sites suffices at lower budgets.

Every raw flag is needed for detection, even adaptively, **iff**
```
k ≥ #{a submask of r : a<n}.
```
At r=9, (1+z)^9=1+z+z^8+z^9, so with four allowed contacts the answer is exactly n, not just the previously known lower bound 2(n−16)/9. For sufficiently long horizons two allowed contacts force the last eight individual reads and three force the last nine, separate from the asymptotically sharp n/8+O(1) total budget in the linked work.

For *fixed* localization on k-sparse tapes the same criterion uses 2k, since every tape of weight at most 2k splits into the XOR of two tapes each of weight at most k. Thus two contacts at width nine already force all raw reads for fixed localization; the statement does not assert that adaptive localization needs n below the detection threshold.

## Sharp robustness above the detection threshold

Allow up to e adversarially false answers and allow repetitions. At or above the full-read threshold, fixed detection costs exactly n(2e+1); adaptive detection costs exactly n(e+1)+e. These also suffice for learning the full flag vector and hence locating the tape.

* Fixed lower bound: the truthful output words of zero and each singleton must have distance ≥2e+1. They differ just at the repeats of their one coordinate. Repetition and majority attain equality.
* Adaptive lower bound: the all-zero answer path must collect at least e+1 zeros on every coordinate, or its singleton remains compatible. Choose the last coordinate to reach e+1 zeros on that path, and change the strategy of the answering adversary just before that next read. All other coordinates already have e+1 zeros; the chosen one has e. Answer 1 for its next e reads, and 0 everywhere else and thereafter. Until another 0 at the chosen coordinate, both zero and its singleton are consistent with at most e false answers. Thus at least (n−1)(e+1)+(2e+1) reads are necessary. This also works for e=0.
* Adaptive upper bound: process each coordinate until one answer has occurred e+1 times. It must be correct. Over the entire transcript at most e answers are incorrect, so there can be at most e reads besides the n(e+1) correct ones.

## Reuse and replay

The marked K4 XOR makes each factor of the inverse a composition of named shift toggles; the omitted pivot calculation depends on the *slot*, not an unmarked tournament class. [THM-1283's terminal endpoint transfer](https://github.com/eliottcassidy2000/math/blob/f44bc6e825b9e3279f5b11bbf8f9093954b6a8d8/01-canon/theorems/THM-1283-terminal-endpoint-transfer-and-gcd-tax.md) suggests retaining the terminal truncation instead of applying the infinite cost to the last sites. [The ramified phase comparison / sign-wall section](https://github.com/eliottcassidy2000/math/blob/f44bc6e825b9e3279f5b11bbf8f9093954b6a8d8/05-knowledge/results/structural_laws_for_ramified_transport_20261209/README.md) motivates distinguishing an endpoint parity observation from a paid sequence of observations; its lattice and ramification do not carry over. The [older square-edge clock](https://github.com/eliottcassidy2000/math/blob/b06b8ede5ec8bdcf8f8147871a726508aa580343/05-knowledge/results/zenodo_square_20260925.md) supplies the marked-reflection precedent; the [signed Rédei join](https://github.com/eliottcassidy2000/math/blob/22a79703856534bcfb53dcce8e428142f75f0059/01-canon/theorems/THM-1936-signed-redei-join-multiplicative.md) distinguishes valid factorization from structural loss under forgetting signs. Here factorization is exact over F2, and neither the integer Pascal debt nor the modular-content inverse makes actual prime contacts externally prescribable.

Replay: all 52,480 width/horizon/slot choices r=1..64, n=1..40 and i=0..n−1. Start with the unit flag, run r descending passes `a[j] ^= a[j-1]`, compare every coordinate with the submask formula, and then apply r ascending passes of the same operations (inverse of a descending pass). Every resulting vector was exactly the original unit flag.
