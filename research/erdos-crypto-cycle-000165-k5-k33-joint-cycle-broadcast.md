# Cycle session 9/223 — 000165: K5 vs K3,3 and the exact two-symbol saving of a shared seam

Start 157, current 165, next 166. [Source](https://github.com/anthropics/crypto-notes/tree/a9d52cd52f439085d5bcb306a8c318cd258878e9/notes/000165-ram-nondeterministic-linear-time): read README and certificate proof sections on links, phases, labeled records, swap orbits and padded sums. We isolate a mathematical one-letter known-record model, not a new time-hierarchy lower bound or an implementation of the RAM certificate.

A directed graph G has one independent field symbol for each arc (or an arbitrary nonnegative integer number w_e). Each vertex knows all outgoing symbols and wants all incoming symbols. A common broadcast is a deterministic function of all symbols. Let W be total number of symbols, τ_w min weight of an arc set meeting every directed cycle, ν_w maximum number of directed cycles packed with capacities w_e.

Always W−τ_w≤broadcast cost≤W−ν_w. For the lower bound fix all symbols on a minimum feedback set. In the remaining DAG, a sink knows all its outgoing symbols (they were fixed or absent), therefore decodes incoming symbols using the broadcast. Iterate sink deletion, recovering all W−τ_w independent unfixed symbols, so the broadcast must distinguish at least |F|^(W−τ_w) possibilities, even if nonlinear. For the upper bound, a packed cycle with ℓ symbols needs only ℓ−1 sums of successive symbols: every vertex knows its own outgoing symbol and so recovers all of the cycle. Send leftover symbols independently.

For every orientation of a graph with **no K3,3 minor**, these two bounds coincide, including arbitrary integer message lengths. This follows directly from the cycle-inequality total-dual-integrality theorem of [Barahona, Fonlupt and Mahjoub, 1994](https://doi.org/10.1137/S0895480190182691), which includes planar graphs and K5. Thus the one-letter swap-pair cache can use longer directed cycles and exact min-cost feedback bookkeeping. In particular every orientation of K5 has an optimal scalar linear broadcast via disjoint-symbol cycle packing, rather than planarity being the necessary condition.

## K3,3: where the cycle argument breaks, but exact joint coding survives
Label shores L_i,R_i (i=1,2,3). Orient the three matched edges R_i→L_i and all six unmatched edges L_i→R_j. Write a_j for the symbol of R_j→L_j, and b_ij for L_i→R_j (i≠j). Every directed cycle spends at least two of the three reverse matching edges; thus ν=1. Three 4-cycles, one for each pair of matched indices, have empty common arc intersection, so τ≥2. Removing any two reverse matching arcs suffices; τ=2. The cycle-packing code costs 8, while the acyclic information lower bound is 7.

Seven linear broadcasts suffice, over **any field**: for each j, send b_ij−a_j for its two i≠j, and also send a₁+a₂+a₃. Receiver R_j already knows a_j, so both incoming symbols recover. Receiver L_i knows b_ij for both j≠i, hence recovers both a_j from their differences, and the final parity gives its demanded a_i. This is a true coupled three-register code, not a packing of disjoint cycles; the two-symbol saving cannot be obtained by cycle packing.

All 512 labeled orientations of K3,3 checked by enumerating vertex orders (feedback) and all directed cycles (packing):
- τ=ν=0: 230
- τ=ν=1: 270
- τ=2, ν=1: 12.
The 12 exceptional orientations are exactly the six reverse-matching patterns and their reverses: each pattern is distinct, each has the proved gap, and the exhaustive count is 12. Swapping shores reduces converse orientations to the same seven-broadcast construction. Hence **every unit-message orientation of K3,3 attains the acyclic lower bound**, but twelve need joint coding beyond disjoint cycles. Arbitrary unequal weights in this exceptional carrier are not claimed solved.

All 1024 labeled K5 orientations independently checked:
- τ=ν=0: 120, optimal cost10
- τ=ν=1: 480, cost9
- τ=ν=2: 400, cost8
- τ=ν=3: 24, cost7.
The 24 extremal regular pentagons share cost7 with the exceptional six-vertex K3,3, but only the latter needs a noncycle-packing code for optimality. Numeric echo is distinct from mechanism: 7 is nine-minus-two versus ten-minus-three.

One full unit-weight witness and cycle masks from replay:
{
 "K5": {
  "hist": {
   "0,0": 120,
   "1,1": 480,
   "2,2": 400,
   "3,3": 24
  }
 },
 "K33": {
  "hist": {
   "0,0": 230,
   "1,1": 270,
   "2,1": 12
  },
  "bad": {
   "tau": 2,
   "nu": 1,
   "dirs": [
    [
     0,
     3
    ],
    [
     0,
     4
    ],
    [
     5,
     0
    ],
    [
     1,
     3
    ],
    [
     4,
     1
    ],
    [
     1,
     5
    ],
    [
     3,
     2
    ],
    [
     2,
     4
    ],
    [
     2,
     5
    ]
   ],
   "cycles": [
    245,
    325,
    350,
    54,
    216
   ]
  }
 }
}

## Transfer
- [October Tutte cographic excluded-minor prime banks](https://github.com/eliottcassidy2000/math/commit/f702f23abcdd4d7cbe5ac66c2fcad077c245072d): K3,3 and K5 are different cographic carriers; their cycle-coding integrality behavior differs even when both are nonplanar.
- [October triangle-group regular maps](https://github.com/eliottcassidy2000/math/commit/4e324540738c34b98da4cb8cdfda88e27bd847ce): K5 arises from a square torus map, K3,3 from honeycomb torus; genus alone does not determine the coding gap.
- [October two-sheet Collatz receipts](https://github.com/eliottcassidy2000/math/commit/9eb19b215d607cc822e81e0e4e27bcce0e102718): separate endpoint receipts may overlap and fail to close a global lift. Here the single three-way parity is precisely the shared receipt that succeeds where separate directed cycles cannot.

Nemenyi's finite-frame obstruction and shared named gluing discussion: the exception is not an inability to represent the carrier finitely, but a finite model where separate cycle resources fail and a common linear relation repairs them. Kaczynski's prior equal-length multi-letter swap rank bound remains distinct; this new theorem is the one-letter arbitrary-length orientation class and exact three-register K3,3 exception. No new unrestricted hierarchy, Collatz, Erdős or shtuka theorem is implied.
