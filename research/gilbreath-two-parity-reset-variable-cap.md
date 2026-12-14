# Two parity registers give the exact reset cost under changing caps

**Proved for freely chosen nonnegative drivers with prescribed time-dependent caps.** It extends the [constant-cap reset theorem](https://github.com/eliottcassidy2000/math/commit/02a185ea13da9ec76f3b5d90a90f6690acc79f5a). This is not a statement about which driver words are realized by primes.

Write I(a,n)={a,a+2,...,a+2(n−1)} for a∈{0,1}. Start from I(a,n). For each stage j choose a driver 0≤e≤C_j and apply f_e(h)=|h−e| to all heights. At each horizon and for each parity a, it suffices to retain a single feasible state: the normalized interval with the smallest cardinality in that parity. The whole frontier has at most two states. The exact first reset is the first horizon where either cardinality is one; for a reset specifically to zero, use the even register alone. Predecessor pointers recover an optimal word.

## Transition and domination

The image of any step-two interval is another step-two interval: if e lies in the hull, the two reflected sides have the same parity and start at zero or one (an entry at e contributes zero); outside the hull the map is monotone affine. The image size is n−min(L,R), with L,R the counts strictly below and above e. For incoming parity a and prescribed outgoing parity b only e≡a+b (mod 2) is allowed. On I(a,n), the loss is maximized at an admissible driver nearest the midpoint a+n−1, since min(L,R) depends only on the distance to that midpoint and decreases as it increases. Choose the smaller in a tie. If that driver is below the hull, it must be 0 and a=1, giving a normalized image anyway. If it is above the hull, the nearest such driver is at most one above the top, since the least admissible driver in the parity is 0 or 1 and caps are initial intervals. Its minimum image is then one. Thus the minimizing transition always produces a normalized interval. One can evaluate it in O(1) arithmetic by clamping to the allowed parity grid.

Any nonnegative step-two interval S of incoming parity a and size N is I(a,N)+2k, k≥0. If a feasible driver e has e≥2k, the identical image is obtained by e−2k on I(a,N), with the same driver parity and still under the cap. If e<2k, that driver on S folds nothing; the optimum on I(a,N) is at least as good. If n≤N, the normalized inclusion I(a,n)⊆I(a,N) shows that for each driver the smaller one never produces more images. These facts prove that the smallest normalized representative dominates *every* competing state for either attainable next parity. Induction now proves the two-register algorithm and its O(r) time for r caps (integer arithmetic).

For the fixed-cap single-reset problem, the two-stage formula remains the shorter answer. Under moving caps the parity register matters: starting from {0,2,4,6}, cap 3 gives two odd heights using 3, but the best even outcome has three heights (driver 2). The theorem applies to every finite prefix of an infinite cap schedule without finite-window assumptions about the prime data.

## Independent exhaustive check

For d=0,...,17 and all triples of caps in {0,...,4} (2,250 schedules), enumerate all allowed words at all three horizons, literally forming each image. In 6,750 horizon checks the two recurrences matched both exact cardinalities and each was realized by a normalized interval. The proof above covers arbitrary horizons and caps.
