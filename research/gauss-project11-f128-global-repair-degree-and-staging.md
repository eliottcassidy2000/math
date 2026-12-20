# The F128 global radial optima require degree eight

All 36 [Littlewood global-optimal palettes](https://github.com/eliottcassidy2000/math/blob/2e7812fef74fdbf6d5c6b6aaf9cf8397edc64a4c/research/littlewood-project11-radial-f128-exact-global-repair.md) realize their 7,525-edit repair with Boolean correction degree eight; none does at degree seven. With degree-eight endpoints the least first-stage cap is 7,217 for any specified direction, or 7,273 when the direction is named after the palette is fixed. This concerns Boolean correction on the finite binary quotient, not the reduced field-polynomial degree or integral descent.

## Degree certificate

On V=F128²/F2² write the correction to the coordinatewise trace. The 4096 quotient points have 586 Frobenius orbits. The 4-corner majority choices on each orbit are an affine subset of F2², with 0, 1, or 2 free binary directions. Boolean degree ≤11−s is equivalent to vanishing against every invariant Boolean test of degree ≤s, in each output bit, by the [F32 dual pairing argument](https://github.com/eliottcassidy2000/absolute-shtuka/blob/8dedcecf680e11f9630dcfd2a2e726f7188c80f2/research/gauss-project11-radial-nearest-repair-boolean-degree.md). Because orbit sizes are odd, each contribution to an invariant test pairing is its value at just one representative.

The scalar test dimensions for s=0,1,2,3,4 are 1,1,13,41,116. At s=3, for every optimal palette the free majority directions span all 82 syndrome coordinates. At s=4 the span has full column rank, but the target lies outside it for every palette. The counts of free directions before imposing the checks are 120 (6 palettes), 126 (12), 130 (12), and 131 (6). Hence at degree eight the numbers of surviving endpoints per palette are respectively 2^38, 2^44, 2^48 and 2^49. They give 6,968,154,941,030,400 ordered optimal (palette, endpoint) pairs, not necessarily distinct endpoint functions. By [Weil's odd-clock averaging](https://github.com/eliottcassidy2000/math/blob/f703a0f735d6a707f6bab150f6bf45e92e6e0567/research/weil-project11-radial-nearest-averaging-and-clockless-census.md), dropping Frobenius does not lower this minimum degree.

## First-stage budgets

Use the [per-matching geodesic charge](https://github.com/eliottcassidy2000/absolute-shtuka/blob/602d06b0e19d0508044f389214483d56d3ebaac5/research/gauss-project11-degree-five-geodesic-repair.md): for each bad pair add 1 when it contains the chosen majority label and 2 otherwise. The minimum first-stage charge is independent of which majority label is chosen. The sorted three-direction budgets are below, with six named palettes per line:

    7217,7273,7273
    7231,7315,7329
    7245,7287,7301
    7259,7259,7273
    7259,7273,7315
    7287,7287,7301

The first line yields the best named-direction budget, and the first and fourth yield the best worst-direction budget. All these palettes have a degree-eight endpoint, which can be fixed before the direction is named. There is no degree cap on the intermediate repair.

## Replay

In Littlewood's replay raise the witness limit from 6 to 36. Form quotient indices u=(x>>1)+64(y>>1) on even representatives; the squaring map is (x²>>1)+64(y²>>1). Group the indices into orbits. For each s, form columns indexed by masks of weight ≤s, including 0: at an orbit O use XOR_{u in O} 1[(u&m)=m]. Retain independent evaluation columns by binary elimination. At each orbit evaluate those columns, forming a scalar test vector w. Compute the four labels P(X,Y)+(Tr(X),Tr(Y)) and the majority list S. Put the two-bit label a into the syndrome as (a₁w,a₂w). XOR contributions of the first choice in every S to form the target. For each alternative in S add the syndrome of its difference from the first choice to the generator list. A nearest repair meets the degree bound iff the target is in this binary span, with count 2^(sum log2|S| − rank) when consistent. For the staging table apply the local charge to each direction independently and multiply by orbit size before summing.
