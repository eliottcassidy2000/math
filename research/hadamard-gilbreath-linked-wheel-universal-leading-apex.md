# Linked wheel factors can certify a Gilbreath apex no proper subproduct certifies

This combines [the parity-toll envelope](https://github.com/eliottcassidy2000/math/commit/8dd8593a7355d954590f5319f6eb00bdfdf19125) and the [perpendicular staircase's arithmetic transport](https://github.com/eliottcassidy2000/math/blob/463e2e2b9e9fc2f75c78e7f3faaa93e7d8590ade/research/gauss_gilbreath_perpendicular_staircase_dyadic_rigidity_20261213.md) with an exact common-address constraint. It is a finite universal completion result, not a proof of Gilbreath for all primes.

## Linked state, not marginal certificates

Start at the second prime 3. A completion is a tape of positive integer half-gaps x_i in finite given sets. Its endpoint at step i is n_i=3+2Σ_(j≤i)x_j. Every wheel coordinate must refer to this *same* endpoint. In an exact transfer, maintain the current endpoint (or its common CRT address with small-prime equality flags), the right boundary diagonal of the difference triangle, and an irreversible bad flag. When appending x to the old diagonal (d₀,…,d_(k−1)), set e₀=x and e_(j+1)=|e_j−d_j|. This is exactly the new right diagonal; its final value is the new left apex, since this final row has one entry. Advance every wheel residue with the same x, update the bad flag if the new apex exceeds one, and sum counts over equal joint states. Running the endpoint filters on separate completion spaces and forgetting the diagonal attachment cannot give this conclusion.

Why this is the genuine *leading-edge* test: the first full difference row of the initial prime tape starts with 1 and continues with twice the half-gap tape. Every later even tail is twice an iterated absolute difference row of that tape. While the leading cell is 1, its next value is |1−2a|, where a is the left cell of the current half-gap row. This equals 1 exactly when a∈{0,1}. Thus binary half-gap left cells through depth 7 certify the original leading ones through the ninth difference row.

## A fully marked 256-completion fixture

Allow these eight half-gap sets independently, in order:
    (1,5), (1,3), (2,4), (1,4), (2,6), (1,3), (2,3), (1,3).

Use the wheel {3,5,7}; an endpoint equal to a wheel prime is allowed. The observed consecutive-prime tape (1,1,2,1,2,1,2,3) is in the box, but the checker does not use it or the magnitudes of the actual gaps. Counts by exact surviving mask, bits 1,2,4 for 3,5,7 respectively:
    mask:          0   1  2  3   4  5   6  7
    common wall:   1   4  0  1   4  4   6  4
    fails wall:  143  15  6  1  54  3  10  0

All four joint completions have the very same original leading apex, 1, at every tested depth. Their terminal two-valued half-gap cells need not be the same. All selected endpoints of all four candidates happen to be prime, but three candidates skip primes, so neither primality of every selected endpoint nor this wall certificate forces consecutive-prime adjacency.

The necessity of all three wheel factors is simultaneous, with this same input box:
* Without 7, the tape (5,3,2,4,6,3,2,3) passes 3 and 5; its first half-gap apex is 5.
* Without 5, the tape (1,1,2,1,6,3,3,3) passes 3 and 7; its depth-four apex is 3.
* Without 3, the tape (1,3,4,4,2,1,2,1) passes 5 and 7; its depth-one apex is 2.

The good tapes are (1,1,2,1,2,1,2,3), (1,1,2,1,2,3,3,1), (1,1,2,4,6,3,2,1), and (1,1,2,4,6,3,2,3). The fixture proves a strictly joint assertion: no proper subproduct of the same three wheel filters suffices to force the wall, yet every completion of the full linked coarse data gives it.

## Backward reflection and the exact large-gap fence

For a given old diagonal, the set of allowed next entries x is computed without searching arbitrary magnitudes. Start with S={0,1} at the apex and for j=k−1 down to 0 replace S by ((d_j+S)∪(d_j−S))∩Z_≥0. This is the exact inverse image of S under y↦|y−d_j|. Intersect with the raw set and the congruence classes of the common endpoint. In particular if x≥Σd_j, every fold subtracts, and the new apex is exactly x−Σd_j. A next half-gap x>1+Σd_j breaks the wall, not just an upper bound. Every fixed finite wheel still admits arbitrarily large such extensions (choose the endpoint to be 1 modulo the wheel product). Thus a global proof by this method must bring in a height or genuine adjacency restriction, not just more unlinked local passes.

## Independent replay

    from itertools import product
    sets = [(1,5),(1,3),(2,4),(1,4),(2,6),(1,3),(2,3),(1,3)]
    good, bad = [0]*8, [0]*8
    for tape in product(*sets):
        n, mask = 3, 7
        for x in tape:
            n += 2*x
            for j,p in enumerate((3,5,7)):
                if n != p and n % p == 0:
                    mask &= ~(1 << j)
        row, ok = list(tape), True
        while row:
            ok &= row[0] <= 1
            row = [abs(a-b) for a,b in zip(row,row[1:])]
        (good if ok else bad)[mask] += 1
    assert good == [1,4,0,1,4,4,6,4]
    assert bad == [143,15,6,1,54,3,10,0]
