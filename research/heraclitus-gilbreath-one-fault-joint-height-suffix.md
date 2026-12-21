# Debit the same fault on both sides of a Gilbreath reset

[Euclid's finite robustness](https://github.com/eliottcassidy2000/math/blob/487328859562f3ad0379ca81f752da2677fa553b/research/euclid-gilbreath-dyadic-zero-band-raw-ending-edit-distance.md) and [Littlewood's sharp million-gap two-cap lengths](https://github.com/eliottcassidy2000/math/blob/d00869b198e95da13a25677e4ed9ca66fe38d2c5/research/littlewood-gilbreath-million-gap-sharp-single-raw-error-cutoffs.md) charge a fault against the suffix under a fixed incoming cap. [Nemenyi's joint clean margin](https://github.com/eliottcassidy2000/math/blob/8ec80d04bff16600fa9d2c44a494503456eac62c/research/nemenyi-gilbreath-million-gap-joint-chord-and-height-nine-margin.md) compares each suffix with its own incoming box. The new extension retains the SAME hypothesized fault in both computations.

For one observed parity tape and an independently supplied cap profile U_r, consider the observed tape and every single named raw flip. In scenario f, propagate its first R driver parities and appended parity through the step-two interval box to get an upper endpoint H_f. Count W_f post-reset ones through the read limit. Accept exactly when every scenario satisfies H_f ≤ W_f+1. This is exact in the independent-lift model **conditional on each named fault**, since upper interval endpoints are attained in that model. It is sound for the coupled tape, but an unsafe box scenario need not come from actual consecutive primes.

It is generally strictly stronger than comparing max_f H_f to min_f W_f+1. Those extrema can come from different faults. The binary reset and cap profile are still required facts; the fault is a wrong observation, not an actual alteration of that profile.

For an O(R²+K log K) implementation use the [signed Pascal transform](https://github.com/eliottcassidy2000/math/blob/6972ff39a25c27cf9e695d3ea68305178f7aca43/research/heraclitus-gilbreath-signed-pascal-gap-and-prime-ending-faults.md) to compute all W_f. Only the most recent R old gap offsets (or R+1 old endings) can alter the pre-reset drivers at all. The appended half-gap itself is also in the height observation: a wrong newest ending at p_(j+1) changes just h parity; a wrong p_j ending changes h parity **and** the old suffix. All other remote faults use the clean H_f, not a newly recomputed box.

## Exact finite panel

Use 8,192 half-gaps from 3 to 84,053. The actual top cap is 36; the first globally binary row of this finite panel is 64. Supply the exact integer row maxima up to that reset. With j indexing the appended half-gap from zero, and observing min(j,K) old gap parities plus the appended parity (or the corresponding ending labels), the sharp driver lengths for the common tail j≥84 are:

| Scenario | K | Endpoint witnessing that K−1 fails |
|---|---:|---:|
| Clean | 103 | j=1104, prime 8887 |
| At most one wrong half-gap parity | 120 | j=1126, prime 9103 |
| At most one wrong prime-ending color | 115 | j=1126, prime 9103 |

At both noisy stages at their respective sharp K, the joint worst margin is zero (H=19, W=18); one fewer old report gives H=19, W=17. Both are witnessed by offset 68, read as a gap offset or an ending offset respectively. But the test that combines separately optimized extrema gives margin **−2** at K=120 in the gap model and **−1** at K=115 in the ending model. This makes prime 9103 a genuine sharp disagreement between the tests; the cap is not being quietly tightened using an exact gap or driver. The last positions unresolved even up to 192 drivers are j=75 in the clean test and j=83 in each one-fault test, so these do not enter the common tail. The two noisy lengths are not directly comparable as physical read counts: the gap read also observes h, while the ending read starts one label earlier and ends at p_(j+1).

## Replay outline

Generate the 8,193 consecutive odd primes by sieve. Compute U by repeatedly taking absolute differences until the row maximum is at most one. Separately compute driver parities by repeatedly XORing adjacent bits, reading row r at column j−1−r. For a cutoff K let F=min(j,K). Use:
```
no fault:    h-bit and driver bits unchanged
gap k=-1:    flip h-bit only
gap 0≤k<F:   flip driver r iff k is a submask of r
ending t=-1: flip h-bit only
ending 0≤t≤F: flip driver r iff t is a submask of r+1;
               also flip h-bit iff t=0
```
Start each scenario's interval with all values of the observed h parity up to U_0. For row r<R let a be the scenario driver bit, b the greatest value ≤U_r of parity a. The interval [l,u] becomes [max((l−a) mod 2,a−u,l−b), max(|l−b|,|u−a|)]. After R, find the first row-budget where the actual scenario's binary count reaches H_f−1. The maximum of those first hits and the clean first hit is the exact box budget per endpoint. Scan j from 64 through 8191 with F≤192; this yields the cutoffs and finite failures above. An independent witness check explicitly toggled the raw tape and rebuilt its Pascal rows, rather than using the submask formulas to check themselves.

This is a finite fault-tolerant height/suffix comparison. It neither derives the reset on a new prime window nor rules out silent collars.
