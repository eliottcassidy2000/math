# Exact universal scales at eight, nine and ten sheets

**PROVED for the abstract bounded orientation model.** Extend the [seven-sheet stock-lattice law](https://github.com/eliottcassidy2000/math/blob/2c5691d43c8186d5060c968bc562b454d5b02f71/research/deck-orientation-seven-sheet-sharp-stock-multiplier-sixty.md) and the [dimension-uniform eventual period](https://github.com/eliottcassidy2000/math/blob/046cd787e68275396200f95908d0fc2bd9f8e867/research/deck-orientation-dimension-uniform-eventual-scaling-law.md). The stock-lattice universal multipliers are exactly the positive multiples shown:

| Sheets | Least universal scale |
|---:|---:|
| 8 | 2,520 |
| 9 | 12,252,240 |
| 10 | 5,342,931,457,063,200 |

The immediate mechanism is a short walk in the quotient of a *single* vertex basis, not independent coordinate rounding or an average over packing vertices.

## Setup and exactness criterion

For n sheets use the columns (1,w) with w in the Boolean (n−1)-cube. Capacities are nonnegative integers. A target is assumed integral, fractionally feasible, and in the integer span of positive-capacity columns. Scaling multiplies both target and capacities. Define D_n as the maximum absolute determinant of an augmented n-column cube basis. Define L_n as the least common multiple of the largest Smith invariant factors of those same bases. Then:

1. Every stock-lattice universal multiplier at n sheets is divisible by L_(n−1).
2. Every positive multiple h of L_(n−1) satisfying h≥D_n(D_n−1) works.

In particular whenever L_(n−1)≥D_n(D_n−1), the exact universal spectrum is the multiples of L_(n−1), with **no small missing multiples**.

**Necessity (keep the face named).** Take any invertible (n−1)-sheet basis B with quotient exponent e. Choose an integral target of exact order e in Z^(n−1)/BZ^(n−1), and subtract an integer basis vector combination so that the fractional basis solution has every coordinate in [0,1). This gives a feasible unit-capacity request. Embed its words with last bit 0 and append all words with last bit 1 at unit capacity. These extra words have differences spanning the old relative coordinate directions. Together with any one old column and an extra column they span the entire augmented lattice (subtract those relative directions to get the first and last coordinate unit vectors). But last margin zero forces all extra columns unused at every scale. The basis solution on the face is unique, so packing is possible exactly at multiples of e. Taking the least common multiple establishes the claim.

**Sufficiency (keep the signed correction named).** Work at any vertex of the unscaled packing polytope. The columns of its strictly between-bound variables are independent, and all other amounts are already integers. If there are r≤n−1 such variables, select r independent rows for these columns, including the all-ones row. This is an r-sheet cube basis. Its Smith exponent divides L_(n−1): translating a cube word to zero by bit-complementing gives an integral augmented row operation, and adding extra singleton coordinate columns embeds the normalized basis with a unimodular identity block. Hence all fractional coordinates clear at scale h.

Otherwise all n basis variables are strictly between bounds. Fix the remaining variables at their prescribed bounds, let b' be the residual integral request, and write Δ=|det B|. In Z^n/BZ^n, the positive-capacity nonbasis words generate a subgroup containing [b']; attach a plus sign to a word at its lower bound and a minus sign at its upper bound. The signs change the directed edges but not the generated finite subgroup, and nonnegative walks reach every element of that subgroup. A shortest directed walk to [h b'] uses at most Δ−1 steps, since repeated intermediate residues may be removed. Spend those signed steps by moving the corresponding nonbasis allocations inward. Their available capacity is at least h per word, hence the moves fit. At each basis coordinate, a single step changes the amount by at most D_n/Δ by Cramer's rule. The whole correction costs at most (Δ−1)D_n/Δ. Before the correction the scaled strictly between-bound coordinate has distance at least h/Δ from either capacity wall, so it remains inside the box. The chosen residue makes the corrected basis allocation integral. This proves sufficiency without assuming a cyclic quotient or a single generator.

## Evaluating the constants

An augmented cube basis is equivalent to the first row/column 1 followed by a Boolean difference matrix: complement the relative bits where the first word has 1, then subtract the first column. This preserves the augmented integral lattice up to row isomorphism. The first Smith invariant is a unit and the remaining invariants are exactly those of the binary difference matrix. Conversely every nonsingular binary matrix occurs by adjoining the zero word.

[Živković, *Classification of small (0,1) matrices*, Table A.3](https://arxiv.org/pdf/math/0511636#page=35) gives the needed largest Smith factors. At binary orders 6, 7 and 8 these are respectively 1 through 9, 1 through 18, and 1 through 40 plus 42. At order 7, the determinant-32 class contributes exponent 4, **not** 32; at order 8 the exponent 42 adds no factor to lcm(1,…,40). Their least common multiples give the displayed table. For the three sufficiency checks we may use the Hadamard bounds D_8≤32, D_9≤76, D_10≤195, obtained by converting an augmented cube determinant to an n×n sign determinant and dividing by 2^(n−1). Hence the respective required thresholds are at most 992, 5700 and 37830. Each is already below its lattice period.

The criterion applies in further dimensions when the period beats the quadratic determinant cutoff; it does not show this for every dimension. All statements concern the abstract deck packing, not additional geometric sheets on the sextic.
