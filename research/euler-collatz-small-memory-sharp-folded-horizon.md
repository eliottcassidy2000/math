# Depth folding tightens the small-memory Collatz transport clocks

Apply [Kaczynski’s exact-horizon folding](https://github.com/eliottcassidy2000/math/commit/01643ab0c6f485f3711262accfd87d7c5be32257) to the [smaller odd-table policies](https://github.com/eliottcassidy2000/math/commit/d234568ebe6f986550b6e961cf560cccebd40e8f). For charge dk−n, use the time-h robust values Q_h on units mod 3^r without clipping at zero. If Q_b ≤ Q_a componentwise for b>a, monotonicity gives Q_(b+i)≤Q_(a+i) for every i≥0. Consequently the largest value through time b−1 is an all-depth bound. The finite vector tests give:

| r | charge | pair (a,b) | maximum | sharp-for-fixed-slope upper bound |
|---:|---|---|---:|---|
| 7 | 3k−7 | (12,15) | 9 | floor((7h+9)/3) |
| 8 | 3k−7 | (10,16) | 9 | floor((7h+9)/3) |
| 8 | 7k−16 | (14,21) | 23 | floor((16h+23)/7) |
| 8 | 4k−9 | (22,26) | 14 | floor((9h+14)/4) |
| 9 | 9k−20 | (34,43) | 33 | floor((20h+33)/9) |

In particular 4,374 stored address positions at 4k−9 have additive overhead 3.5 rather than 8.75; the policy additionally needs the folded time phase. At r=9 the 20/9 coefficient uses fewer address positions than the 11/5 r=10 policy, with slightly better overhead than 19/5, but a worse leading rate. These are resource alternatives, not a claim of minimum bit storage.

All constants displayed are sharp at their respective slopes, even for actual endpoints, not just the lifted adversarial game. For 7/3 use h=3 and address 79 mod 81, with unit-preserving cost 10. For all three other slopes use h=6 and address 2023 mod 2187, with cost 17: the charges are respectively 23,14,33. These are verified by the [independent circular exact table](https://github.com/eliottcassidy2000/math/commit/b275b5003c2d50873a15c191f99d664b926b1713).

Replay: use the code in the folding proof above with r,n,d from this table and offsets k≤10, start Q0=0. Iterate exactly to b and assert componentwise Q_b≤Q_a and the displayed maximum over Q0,...,Q_(b−1). No float arithmetic is involved. The all-depth strategy can keep the finite phase modulo b−a after the initial segment: if it has folded to a and another step is needed, use the moves from table b, which satisfy the table-a allowance because Q_b≤Q_a. Thus a full infinite phase axis is not needed. The other endpoint may be a nonunit only on the very last inverse if only h agreement digits were supplied, as before.

Archive roles: the nested Kraft protocols distinguish phase overhead from rate, the Pisano full-state audit motivates componentwise testing rather than scalar coincidence, and the retained ternary-address seam keeps physical endpoints named even when the horizon folds. This prices inverse transport only.
