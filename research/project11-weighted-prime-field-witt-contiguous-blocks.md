# Weighted prime-field Witt packing is contiguous blocks for every extension degree

Let the target coefficient field be F_p and the source F_(p^e), with m marked lanes of common Witt depth d. Sort their positive integer base weights w₁≤⋯≤w_m, scaling by p^j in digit j. The exact strict source cutoff for any additive point retraction reading the whole target register is

    1 + (1+p+⋯+p^(d−1)) C_m,
    C_0=0,
    C_i=min_{1≤r≤min(i,e)} [ C_(i−r)+(p^e−p^(e−r)) w_i ].

Thus contiguous blocks of sizes at most e are sufficient and optimal, with each block priced at its largest weight. This extends [binary adjacent matching](https://github.com/eliottcassidy2000/math/blob/cfb14d8266a11c2168d6b240926d059e146985ed/research/project11-witt-weighted-binary-adjacent-matching-all-lanes.md) to every prime characteristic and extension degree. It does not assume a retraction preserves individual lanes.

## The finite-field column ledger

At depth one each output of the additive retraction is a sum of p-linearized polynomials of the source coordinates. For lane i the coefficient columns of X_i^(p^r), 0≤r<e, are successive Frobenius conjugates: the outputs are F_p-valued, so raising the reduced function to p permutes these exponents cyclically. The sum of the e columns is the i-th standard basis vector, by evaluating on the marked subfield unit.

Any m independent named columns give a nonzero monomial in the reduced kernel indicator: use each chosen X_i^(p^r) exactly p−1 times. To prove this in formal column symbols Z, restrict to the chosen m symbols and use the truncated ring K[Z₁,…,Z_m]/(Z₁^p,…,Z_m^p). An invertible change of the m output linear forms acts on its top monomial by det^(p−1). Indeed diagonal changes and permutations give the asserted factor, and an elementary shear leaves the top monomial unchanged since every off-diagonal term is killed by a p-th power. The product of the (p−1)-st powers of the m output forms therefore has a nonzero coefficient on that top monomial. It survives passage from Z to X: the resulting exponent vector has digit sum m(p−1), whereas any competing formal term needing a carry has smaller digit sum after reduction. The positive exponent reduction modulo p^e−1 is literally cyclic carrying in e positions. Replacing p copies in one position by one in the next strictly decreases the sum of copies and preserves the exponent class; a positive exponent never becomes empty. Lower-order terms of the indicator cannot acquire the top digit sum either.

## Read heaviest lanes first

Process the whole lane blocks from largest weight downwards. The span of all previously processed columns is Frobenius-stable. In the quotient by that span, if the new lane has rank increment r, its **last r consecutive columns** are independent. Here is the elementary consecutive-orbit proof: the first dependence among a sequence v,Fv,F²v,… expresses the first dependent vector in the span of its predecessors. That span is then carried into itself by F, and hence is stable (F is a semilinear bijection on a finite-dimensional space). All subsequent vectors, including the entire cyclic orbit, are in it. So an orbit of span dimension r has its first r vectors independent, starting at any position. Taking the final r gets the desired basis columns.

Their determinant monomial weighs

    (p−1)w_i (p^(e−r)+⋯+p^(e−1)) = (p^e−p^(e−r))w_i.

The rank increment r_i is in [0,e]. On each processed suffix the sum of the increments is at least its number of lanes, because it spans their standard basis vectors. The full sum is m. Therefore one can assign each lane of increment zero to some positive-increment host to its right: a host of increment r has r−1 spare places, and the suffix inequality gives a place at each step scanning right to left. Each resulting block has size r and largest weight at its host. The determinant witness is exactly the cost of one such block partition. In particular it lower-bounds the cheapest block partition, independently of the mixing in the proposed retraction.

## Sort the blocks, then lift

For any block partition, order its blocks by their maximum index, keeping each block's size. Repartition the sorted lanes into contiguous blocks of those sizes in that order. The kth new block ends at the cumulative cardinality of the first k old blocks, which cannot exceed the largest index of their union. Hence its new maximum weight is no higher than its old one. This proves that a minimum is contiguous and yields the recurrence above.

For the upper bound use [packed point transport](https://github.com/eliottcassidy2000/absolute-shtuka/blob/4abd53b113c6aa94624ea7656180348132b36b9d/research/shannon-project11-witt-packed-point-cutoff-all-depths.md) separately on each chosen block: pack r≤e marked digits into one source-field coordinate, use the subspace polynomial and interpolate. The whole block has degree at most (p^e−p^(e−r)) times its largest weight. This weighted bound follows directly from the unit-weight construction by replacing all input weights on the block by their common maximum. The same construction lifts over all common Witt digits with factor 1+p+⋯+p^(d−1). Conversely [the kernel-indicator leading-coefficient recurrence](https://github.com/eliottcassidy2000/absolute-shtuka/blob/bec9adf0fdf4d628b83d3558ab75883a4de1100f/research/shannon-project11-witt-weighted-binary-switch-all-depths.md) applies to arbitrary lane weights and any characteristic and multiplies the depth-one lower degree by that same factor. Because the full register includes the kernel indicator, this is the required cutoff lower bound. Tensor the block retractions for the matching upper bound.

The prime-field target matters in the lower proof: Frobenius cyclically shifts every coefficient column by one p-digit while fixing the output labels. Non-prime target fields, unequal depths, nonlinear maps, and requested clock symmetry are separate questions.
