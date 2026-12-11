# Every periodic Rule 30 torus has density at most three fifths

Use the sheared/reflected Rule 30 map F(a)_i=a_(i+2) XOR (a_(i+1) OR a_i) on an l-ring. Let a be on a temporal cycle of length T. The density of ones is at most 3/5, with equality only for repetitions of the five-site wave 11100, up to phase. This is an extremal result on periodic tori, not on single-seed transients. The local rule is a spatial reflection and translation of the [usual Rule 30 convention](https://www.wolframscience.com/nks/notes-2-1--rule-30/).

## An exact defect ledger

For a mixed row let w be its number of ones, r the number of zero runs, h the number of zero runs of length ≥2, and E the sum of the extra lengths above two in those runs. Then l−w=r+h+E. The OR part of the map has weight w+r, since it fills one zero at the end of each run. Its intersection with the shifted ones a_(i+2) has weight w−h: each occurrence of 001 contributes exactly one shifted one outside the OR. Taking the symmetric difference gives w_next=r+2h. The all-one row immediately maps to zero and cannot occur on a cycle. For the all-zero cycle set r=h=0 and E=l, so the same two formulas hold.

Sum over the T rows, and write W for the number of ones in the torus. Then
```
3lT − 5W = sum_rows [(r−h) + 3E].
```
The right side is literally the number of singleton zero runs plus three times the number of zeros past the second zero in their runs. It is nonnegative. It also gives an integer deficit from the extremal density for every primitive torus, regardless of drift or necklace closure.

## Equality

On an equality cycle every zero run has length two. In such a row, the only output zero blocks are contributed by one runs of length a≥2, one output zero block of length a−1 for each such run. To check this, place an input one run at [0,a−1]: the two preceding zeros occupy −2,−1, the output is one at −2, zero from −1 through a−3 if a≥2, and one at the two trailing positions (with overlap when a=1). Thus the number of zero runs cannot increase, and drops whenever an isolated one is present. Periodicity rules out every drop. Since the next row also has only two-zero runs, all one runs must have length three. Conversely 11100 maps to its one-site translate (drift −1 for the shift S(a)_i=a_(i+1)), with temporal period five and all columns hit. In particular no primitive spatial length larger than five attains equality, even when its temporal period is a multiple of five.

An exhaustive functional-graph replay for l≤15 checked 65,534 states and 106 cycles; equality occurred only at lengths 5, 10 and 15, in each case on the same primitive five-site wave.

This gives a three-to-five transition in a different precise sense from the archived Collatz subdivision: an extremal three-one run forces a five-site period because the two zero sites are unavoidable. It neither identifies the two dynamics nor claims a common carrier for nonextremal waves.

## Archive draws

- [Depth/width carry obstruction](https://github.com/eliottcassidy2000/math/commit/e11da966cd2538635e38482ea1370cfc5109e58a): inspect what sits next to a three-one word rather than treating it as an isolated pattern.
- [Global versus levelwise block identities](https://github.com/eliottcassidy2000/math/commit/d03644f1e4e94a74e8519c738df178b439fe4667): keep the change in row count until the temporal cycle closes.
- [Haar–Collatz frequency blocks](https://github.com/eliottcassidy2000/math/commit/acf4288cf76b90bd066d0ab8e471a4509db2f537): distinguish a block-frequency ledger from a claim about the underlying orbit distribution.
