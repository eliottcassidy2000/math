# An actual one-reversal prime tape has a full mixed fourth-bit basis

The [strict local wheel](https://github.com/eliottcassidy2000/abstract-structures/blob/a2891ca4163828f9bd1ceac473288c01a1e265d9/abstract-concepts/gilbreath-midpoint-sign-sharp-span-and-prime-admissibility.md) and the [billion-prime-endpoint screen for the midpoint](https://github.com/eliottcassidy2000/math/blob/f4966c5faeae94230c114f80c44b755c82c12101/research/littlewood-gilbreath-midpoint-weak-prime-wheel-and-billion-screen.md) concern depth-four marks. The [arbitrary single-mark fourth-bit theorem](https://github.com/eliottcassidy2000/math/blob/f65a2bda8cbea01afa85cc2fe5fe6d17ea5e4d34/research/gilbreath-arbitrary-single-negative-full-mixed-quotient-two-source.md) suggests checking *all* mark depths for actual weakly oriented prime tapes.

**Result.** Among consecutive nine-prime windows with final prime below 10^8, there are 69 with exactly one strict comparison opposite the usual orientation (ties may be labelled usual). None has the mark at either of the two width-eight full-rank mod-eight placements, (4,0) and (4,3). But their fourth-bit mixed rank is full for the compatible one-mark references. The earliest is
```
128981 128983 128987 128993 129001 129011 129023 129037 129049
gaps: 2 4 6 8 10 12 14 12
```
The unique reversal is at (1,6) in rows labelled by right-minus-left, with source row numbered zero. The next row is seven 2s, followed by zeros. Thus this is an actual consecutive-prime realization of the *weak reference*, with 21 ties. No claim is made that the paired perturbation experiments can themselves be realized by perturbing these primes. Nor is the apex anchored at prime 2.

## Concrete paired certificate

Each line lists earlier gate, later gate, and mixed output mask (divide the mixed coefficient-row difference by eight and reduce modulo two):
```
(1,1) (5,1)  {1,2}
(1,3) (2,2)  {3,4}
(1,5) (5,1)  {5,6}
(2,2) (3,2)  {2,4}
(2,3) (3,2)  {3,5}
```
The gates are individually invisible mod four. Every later gate is strictly above the marked row, so its downstream count is the positive-reference binomial. Its count is 2 mod 4, and the parity of the bridge count is one in each case. The earlier parity stencil is unchanged by the signs. The five pairs give edges of a tree on sources 1 through 6; their masks are therefore a basis of the five-dimensional even interior. This makes the example independent of any all-width rank extrapolation.

## Sieve replay

Sieve the primes below 100,000,000 (5,761,455). For each of the 5,761,447 consecutive windows of nine primes, form its eight consecutive gaps. For each new row, count strictly positive and strictly negative right-minus-left comparisons, accumulating the counts across all rows; zero differences are ties. Take absolute values to form the next row. Stop early if both totals exceed one. Count a packet if one final total is exactly one (count both orientations if both qualify; none does in this run). The counts allowing ties are 69; if ties are disallowed the count is zero. There is only one strict near miss that gets through the first *two* rows, starting at 67,073,873 with gaps (6,8,12,18,30,70,24,110); it fails in the third row.

To reproduce the mod-eight placement test, for each putative single mark (h,j) form the signed downstream counts at each gate (u,i):
```
S = C(7-u,i) - 2*[u<h]*C(h-u,i-j)*C(7-h,j)
```
Use the standard out-of-range binomial convention and activate a mod-four-invisible gate if S is 2 mod 4. XOR-reduce the activated Lucas masks on the eight source positions. The only rank-five cases are (4,0) and (4,3).
