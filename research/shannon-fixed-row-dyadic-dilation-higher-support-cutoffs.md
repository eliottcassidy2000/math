# Fixed-row dyadic dilation and exact orders 4, 5, 6

Extends [third-order fixed-row support](https://github.com/eliottcassidy2000/math/commit/111d7fec2a0a84cbae698fdd6aa52c6128a256d5). The distinction is between arbitrary apex vanishing order and requiring the first r−1 oriented difference layers to be fixed. The last r backward unit differences then have only the first input sign diagonal free; hence P=D^r w, with D=1−z and w a signed reachable word of length N−r+1. A positive integer tape with those initial uniform orientations realizes every chart in this model.

**New exact laws in the fixed-row model:**
- r=4, N=3·2^a: minimum 6 for N=6, and exactly 5 for every N≥12.
- r=5 and N dyadic: minimum 8 at N=8, and exactly 6 for every N≥16.
- r=6 and N dyadic: minimum 8 at N=8, and exactly 7 for every N≥16.

This independently attains the unrestricted moment lower bounds of the recent [peer dyadic constructions](https://github.com/eliottcassidy2000/math/commit/bcf0efd06934264eb21355a59b600643e5292ae7) under a stronger fixed-layer requirement in the large dyadic cases. At N=8, order five differs: an unrestricted vanishing-order-five polynomial can have six sites, while the five fixed-row model needs eight.

## Fixed-depth dilation theorem

Any apex polynomial P(z) attainable with r fixed terminal unit differences at N gaps gives P(z^h) attainable with the same r fixed terminal differences at Nh gaps for dyadic h. The proof keeps both signs and layer budget.

Represent P=D^r w where w arises from N−r arbitrary signed expansions from a singleton, with a free diagonal on its last profile. Replace each preceding unit difference by its h-layer dyadic difference compiler D_h=1−z^h, correcting its output diagonal before the next compiler. Lift sign choices to the occupied sites (multiples of h); signs at other zero positions do not matter. This produces w(z^h), up to a named output diagonal, in h(N−r) layers.

Now apply R_h^r using r copies of the dyadic sum compiler, where R_h=(1−z^h)/(1−z). It costs r(h−1) further layers. These sum operators act on arbitrary signed vectors up to a diagonal, not only on unsigned profiles. Finally correct the last output diagonal in the free input signs of the first terminal unit difference, and keep the remaining r−1 unit differences fixed. The output is D^r R_h^r w(z^h)=P(z^h). The exact budget h(N−r)+r(h−1)+r=Nh preserves the fixed initial chart and support. This differs from merely dilating a moment polynomial.

## Explicit attainable base stencils

The order-four five-site polynomial on N=12 is
    P=1−9z^4+16z^6−9z^8+z^12.
Dividing by D^4 gives the unsigned word (1,4,10,20,26,20,10,4,1). The order-five six-site polynomial on N=16 is the dilation by two of the peer order-five N=8 moment stencil:
    P=1−10z^4+16z^6−16z^10+10z^12−z^16.
Its D^5 quotient is (1,5,15,35,60,76,76,60,35,15,5,1).
The order-six seven-site polynomial on N=16 is
    P=1−20z^4+64z^6−90z^8+64z^10−20z^12+z^16.
Its D^6 quotient is (1,6,21,56,106,132,106,56,21,6,1).

All these quotients are genuinely reachable absolute profiles: each step keeps the two ends and independently takes a sum or absolute difference of adjacent entries. Explicit chains from (1):
```
r4 N12:
[[1],[1,1],[1,0,1],[1,1,1,1],[1,2,2,2,1],[1,1,4,4,1,1],[1,2,5,8,5,2,1],[1,3,7,13,13,7,3,1],[1,4,10,20,26,20,10,4,1]]

r5 N16:
[[1],[1,1],[1,0,1],[1,1,1,1],[1,2,2,2,1],[1,1,4,4,1,1],[1,0,5,0,5,0,1],[1,1,5,5,5,5,1,1],[1,2,6,10,10,10,6,2,1],[1,3,8,16,20,20,16,8,3,1],[1,4,11,24,36,40,36,24,11,4,1],[1,5,15,35,60,76,76,60,35,15,5,1]]

r6 N16:
[[1],[1,1],[1,2,1],[1,1,3,1],[1,2,4,2,1],[1,1,6,6,1,1],[1,2,7,12,7,2,1],[1,3,9,19,19,9,3,1],[1,4,12,28,38,28,12,4,1],[1,5,16,40,66,66,40,16,5,1],[1,6,21,56,106,132,106,56,21,6,1]]
```
These certificates are at the level of actual reachable words, rather than unrestricted moment polynomials. Vandermonde supplies the matching lower bounds r+1, and fixed-depth dilation gives every larger indicated dyadic multiple.

## Exact small exceptions

At N=6,r=4 and N=8,r=6 the quotient profile has length three. The only profiles (1,0,1),(1,2,1) follow from one extra step on (1,1). Enumerating the eight signs for each, then D^r, gives these support histograms:
|N,r|profile|counts by support|
|---|---|---|
|6,4|1,0,1|6:4;7:4|
|6,4|1,2,1|7:8|
|8,6|1,0,1|8:4;9:4|
|8,6|1,2,1|9:8|

At N=8,r=5 the four profiles are (1,1,1,1), (1,1,3,1), (1,3,1,1), (1,3,3,1). Of sixteen signings in each, first and last have four support-eight and twelve support-nine; middle two have sixteen support-nine. So eight is sharp. Duplicate signings when a zero occurs are counted as reads, not distinct output polynomials.

## Connections

- [Newton moment fibers and support budgets](https://github.com/eliottcassidy2000/abstract-structures/commit/732b4e67d607b970b82f420e36f6f2a3b712b939): actual integral feasible profiles are more restrictive than moment polynomials. The six→five and eight→six cutoffs demonstrate the extra compatibility.
- [July primitive triangular overlap lattice](https://github.com/eliottcassidy2000/math/commit/367a7644bc1ac3011f9877646a19e1575595d098): a change of scale must preserve marked overlap orientation, not only counts.
- [All-order signed tensor live-run gauge](https://github.com/eliottcassidy2000/math/blob/main/research/gilbreath-all-order-signed-tensor-stabilizer-and-live-run-gauge.md): sign diagonal corrections are carried to the next operation rather than hidden in a scalar profile.

These are finitely certified structured sign circuits with infinite dyadic extensions. Actual prime sign attainability, general Gilbreath, and the pi digit conjecture remain open.
