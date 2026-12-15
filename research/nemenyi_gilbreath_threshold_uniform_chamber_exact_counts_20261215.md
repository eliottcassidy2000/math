# Exact chamber frequencies for dyadic Gilbreath threshold collisions

Use the **uniform sign-chamber model**: choose each strict adjacent-comparison sign in the required triangle independently and fairly. This is a measure on chambers, not on coordinates, primes, or gaps. All sign triangles really occur: reconstruct upwards from positive bottom data by signed partial sums and add a fresh large constant to keep each rebuilt row positive. Every sign stays strict, so the realization is open.

## Inverse integral coefficient count

Fix two names with common support endpoints, whose lower gap is g and whose upper gap is h≤g. Relative to the lower row, the number of folds is g−h. Let e_i denote the standard basis. Start with w=e_g−e_0 of length g+1. A forward fold is a difference matrix followed by a diagonal matrix of signs. To move **the requested read** upwards, solve its transpose equation: a preimage exists exactly if the coordinates of w sum to zero, and for a chosen sign row s it is uniquely

    q_i = −Σ_(j≤i) w_j,     w'_i = s_i q_i     (0≤i<len(w)−1).

Stop at length h+1 and accept exactly ±(e_h−e_0). In other words, the possible read labels are states of a signed partial-sum evolution, with an absorbing refusal whenever total mass is nonzero. Signs in a zero slot still count as two different chambers.

This recurrence evaluates the probability of a formal collision, not just a repetition of the numerical values of a chosen tape. Other rows outside the common support do not affect it. In particular it gives these exact counts (the number of sign bits is the sum of row lengths g,g−1,…,h+1):

| lower gap g | upper gap h | successful assignments | sign bits | probability |
|---:|---:|---:|---:|---:|
| 2 | 1 | 2 | 2 | 1/2 |
| 4 | 2 | 16 | 7 | 1/8 |
| 4 | 1 | 40 | 9 | 5/64 |
| 8 | 4 | 204800 | 26 | 25/8192 |
| 8 | 2 | 4939776 | 33 | 603/1048576 |
| 8 | 1 | 12887808 | 35 | 50343/134217728 |

Pseudocode: if length(w)=h+1, return the indicator of the terminal condition. Otherwise return zero if sum(w)≠0; form q from prefix sums and add the recursive counts of all signed q having zero sum (counting signs with multiplicity). Memoization up to global sign and reversal preserves counts. This computes the displayed table with at most 177 nonterminal canonical states per instance.

## Large dyadic jumps are increasingly rare in this measure

When g is a power of two, the initial polynomial of w reduces modulo two to (1+z)^g. Each successful backwards integration removes one factor 1+z modulo two; signs disappear. After step j, at least 2^popcount(g−j) of the signed entries are nonzero, because precisely that many coefficients are odd. On any one live branch, the next unbiased signs balance the required nonzero charges with probability at most

    b(m)=2^(−m) binom(m,floor(m/2)),

where m is the number of nonzeros. Take absolute values of the charges; the subsets of positive charges with any one fixed sum are an antichain. Counting random maximal subset chains gives the central binomial bound, and b(m) decreases weakly with m. Thus the exact probability is bounded by the product of b(2^popcount(q)) for q=h,…,g−1. For h=1 and g=2^r, using b(m)≤m^(−1/2) and summing binary digit counts gives **P≤2^(−r2^(r−2))=g^(−g/4)**. The central-binomial inequality follows from b(2s)=(2s−1)b(2s−2)/(2s), which even gives 1/sqrt(2s+1); b(2s+1)=b(2s+2). This coexists with the [strict worst-case chambers with long simultaneous returns](https://github.com/eliottcassidy2000/math/blob/d79cfc0fb2cdc3588313f38b9a72ea4a11ee29b6/research/heraclitus_gilbreath_threshold_collision_dyadic_color_sweeps_20261215.md).

## Expected rank defect through three folds

Apply the [exact three-fold classification](https://github.com/eliottcassidy2000/math/blob/390f18fb9e3f53426494afff79332089ef95db03/research/nemenyi_gilbreath_three_fold_threshold_collision_two_chambers_20261215.md) in each chamber. A two-fold return followed by a turn at the next available comparison pair occurs with probability (1/8)(1/2)=1/16, since the turn uses fresh independent signs. Subtract this factored case from 5/64: a new unfactored return occurs with probability 1/64. Thus on N≥5 entries, the expected *generic* defect of the joint sweep through row three is

    [(N−2)+(N−3)+(N−4)]/2 + [(N−4)+(N−5)]/8 + (N−4)/64
    = (113N−364)/64.

No independence across windows is needed for this mean. The count concerns a structural readout under a stated artificial chamber measure. Neither the mean nor its large-jump rarity bound has been transferred to actual consecutive primes or to the prime-2 wall.
