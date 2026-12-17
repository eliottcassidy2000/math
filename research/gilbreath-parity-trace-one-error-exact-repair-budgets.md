# Exact one-error repair budgets for the Gilbreath parity trace

Use the fixed-width neutral-append setting of the [parity observability theorem](https://github.com/eliottcassidy2000/math/blob/10da10d2303409391877bb63f72dd20f28d970bc/research/hardy-gilbreath-binary-tail-weight-parity-observability.md). For width L≥2, retain the known first bit and reorder a full period T=2^ceil(log₂L) as in that theorem. After subtracting the known first-bit contribution the code C_K, K=L−1, evaluates all squarefree Boolean monomials with masks 0≤j<K on the T time addresses.

Put d=ceil(log₂(T−K)), D=2^d and B=T/D. The following are exact **additional** costs after reading the whole period, for one wrong binary report total:

| Additional operation | Minimum worst-case cost |
| --- | ---: |
| Fixed repeats of physical time addresses | T−D |
| Feedback choosing which physical address to repeat | B−1 |
| Fixed additional parity checks, each a parity of actual underlying reports | log₂ B |

These operations differ. A parity computed from the already corrupted reports is not an additional observation. To implement a parity check one needs a separately readable combined probe, not arithmetic on the received word.

## The syndrome sees exactly the low d time bits

The binary dual of C_K is C_(T−K). To see orthogonality, the dot product of monomials with masks j,k is zero unless j OR k = T−1, in which case k≥T−1−j. This is impossible when j<K and k<T−K. Both evaluation families have their asserted dimensions by Boolean Möbius inversion, proving equality with the dual. The constant row detects an error; the dual sees exactly the low d bits of its address: it includes each singleton 2^i for i<d, and every monomial it includes depends only on those bits. Thus the unresolved error class consists of B addresses in one residue class modulo D. Equivalently, the only distance-two pairs in the code differ at two positions in a single such class.

## Sharp repair

For a fixed repeat bank, the expanded code has distance at least three exactly when every within-class pair of addresses has some repeated member. Necessity follows from the distance-two codeword supported on that pair. Sufficiency follows since distance-two words gain a position and everything else already has distance at least three. Therefore repeat all but one of the B addresses in each of the D classes. This proves T−D and also handles an error on a repeat because the expanded code itself corrects one error.

With feedback, get the first-period syndrome. A zero syndrome means the first period is clean. Otherwise the error has already been spent and is at exactly one address of the known class. Repeating an address tests just its candidacy; a negative branch eliminates at most one candidate, so B−1 is necessary and sufficient. For sharpness take the same received word with that syndrome: flipping any of the B candidates gives a distinct legal transmitted word. This also shows log₂ B lower bounds the number of added binary parity observations. It is attained nonadaptively by parities against each of the high time-address bits: the difference between the actual extra parity and the prediction from the received word identifies the high bits of the error. If the error instead hits one extra observation the original period is clean and can be decoded without it.

For L=8 this gives T=8, D=1, and the three costs are 7, 7 and 3. For L=6 the first period still has length 8 but D=4; the costs become 4, 1 and 1. This is a fixed-seam coding theorem, not a forward gap bound. The separation between physical repeats and compound checks is analogous to the [marked side-information read budget](https://github.com/eliottcassidy2000/math/blob/58ac96a3113bf143e3a347518fdc9c36c0d7a884/research/paley-integral-norm-packets-exact-dyadic-signature-and-read-budget.md).
