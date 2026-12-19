# A six-state Zeckendorf board for the 2,4,6,8 twin stencil

**Status: proved finite-wheel rank and phase law; independently replayed.** This does not prove a prime-tuple asymptotic.

Sources: the [2/4/6/8 stencil and 9/8 quartet](https://github.com/eliottcassidy2000/math/blob/8038a74e4e85f31fdb57dfd71ae78df2f31290d7/research/hardy_catalan_cross_ratio_twin_sandwich_rule90_20261214.md), the [Zeckendorf–Ferrers three-carry archive](https://github.com/eliottcassidy2000/math/blob/999bdb2143261fe24be08d259e186205524ac282/05-knowledge/results/zeckendorf_ferrers_three_carries_and_golden_norm_fibers_20261208.md), and the [antipodal divisor carry readout](https://github.com/eliottcassidy2000/math/blob/79d82038e52ff778d1a9714d8db2394ea6cace09/research/weil-cubic-floor-walls-and-optimal-divisor-readout.md). The new matrix retains named sandwich positions, then measures which simultaneous patterns survive instead of forgetting them in a scalar total.

## The eight words and the six that survive

At even translation x, the five consecutive odd slots x+1,x+3,x+5,x+7,x+9 form a five-vertex path. An edge is its two flanks; edge centers are x+2,x+4,x+6,x+8. A disjoint choice of sandwiches is a matching. Its four indicator digits have no neighboring ones, so assigning weights F₂,F₃,F₄,F₅ = 1,2,3,5 identifies the eight matchings with the Zeckendorf addresses 0,…,7. The incidence relation is digit containment, **not** integer comparison. Each edge can be marked prime, or locally clear of the wheel primes. In local arithmetic, mark it only if both flanks are clear.

Modulo 3 an edge is clear exactly when its center is 0 mod 3. On the three x-classes the live sets are {4}, {2,8}, {6}. Hence the downset of admissible templates is exactly the six addresses 0,1,2,3,5,6, and addresses 4={2,6} and 7={4,8} are forbidden. Modulo every odd prime ℓ≥5 the five slots are distinct because their indices 0,…,4 are distinct and 2 is invertible. Such a prime kills at most one slot. Modulo 5, the three phases split in the following way: the double phase gives {2}, {8}, {2,8} in 2,2,1 residues; each singleton phase gives that singleton in 3 residues and empty in 2. So all six exact patterns occur already mod 30 (even translations), with respective counts 4,2,3,3,2,1. They continue to occur on any larger finite wheel, by independently choosing each new prime to avoid the marked flanks and preserving the original causes of all absent edges.

There is also a finite actual-prime certificate for all six rows. For x≥6 the earliest even x in address order 0,1,2,3,5,6 are 18,16,8,6,22,10. The example x=100 from the archive is the address-6 quartet 101,103,107,109. Replayed all even x=6,…,10000 and exact wheel phases through the prime 13.

## The exact rank and readout

For matching template T and exact mask A put Z(A,T)=[T⊆A]. With all matching rows and columns before the wheel, Z is an integral zeta matrix, unit triangular in an inclusion ordering. Restrict rows to the realized six and keep all eight columns: the two forbidden columns vanish and the surviving block is again unit triangular. Thus the map from exact-mask counts to inclusive template counts has rank six over **every** field, with six unit Smith factors. The inverse subtracts counts for strict supersets (Boolean intervals inside the downset).

This also distinguishes the two superficially equal eight-state tables: on p²qr the powered valuation board for a,b≥2 gives all eight support subsets of {p,q,r}. All are represented among nonzero residues since even the full support can use pqr<n. After complementing columns this is the Boolean zeta matrix. Its levels have sizes 1,3,3,1; the four-edge Zeckendorf matching poset has levels 1,4,3. Hence no indexing can identify their containment relations, even before the mod-3 rank loss. The shared mechanism is integral incidence and named exclusions, not an isomorphism of the addresses.

## Inclusive and exact wheel probabilities

Take x uniformly even modulo twice a squarefree wheel containing 3 and 5; let s=(1/3)∏_{ℓ≥5}(1−2/ℓ) and t=(1/3)∏_{ℓ≥5}(1−4/ℓ), over included primes. A requested singleton has probability s. The only permitted requested double is {2,8}; its probability is t. This follows by CRT since each requested set of k disjoint sandwiches uses 2k distinct flanks at each ℓ≥5 and exactly one phase at 3. The exact probabilities in address order are

    1−4s+t, s−t, s, s, s−t, t.

Therefore the local conditional chance of 8 given 2 is ∏(ℓ−4)/(ℓ−2), and the inclusive pair-versus-product ratio is 3∏(1−4/(ℓ−2)²), not 1. This is exact on a finite wheel and does not substitute for an all-prime joint count.

The older golden companion phase {α(x+1)}, α=1/φ, is equidistributed on each of these wheel masks after conditioning on any mask of positive mass: each mask is a finite union of arithmetic progressions, and the phase on every progression is an irrational rotation. The same holds even if the companion width floor(α(x+1)) is prescribed modulo any fixed m: on an arithmetic progression the fractional part of α(x+1)/m is uniform, and its integer cell after rescaling by m records that residue. So a fixed golden phase cut cannot selectively kill one of the six wheel masks. A proof using this construction has to control actual prime weights inside the surviving marked rows, not add another fixed phase cut. In particular the address-6 row for x≥6 is precisely the standard four-prime pattern at x+1,x+3,x+7,x+9.
