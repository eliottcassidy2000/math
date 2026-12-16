# The 64 Sudoku ghosts are a marked tournament address grid

Distinguish the three residue classes and work with column multisets on 0,...,8. The all-polynomial mod-9 shadow of the legal column consists of four options per residue: the distinct triple, or three copies of one symbol. See [Euler's exact shadow and solver comparison](https://github.com/eliottcassidy2000/math/blob/32c2eb476541351f55404b50e60e895b71703734/research/sudoku-mod9-polynomial-shadow-and-exact-separator.md). The result below reconstructs the entire multiset; this is not the board-validity-only problem of [Hadamard's five-trit bank](https://github.com/eliottcassidy2000/math/blob/20de8307debe7d3a39806905380d627ce820fb59/research/sudoku-mod27-five-additive-trits.md).

## The additive reports

For symbols r+3t in class r, use
a = (sum (x-r)^2 - 45)/9 mod 3,
y = (sum (x-r) - 9)/9 mod 3.
The sums are restricted to the class; both numerators are divisible by 9. The distinct triple gives (0,0). A triple at r+3t gives (1,t-1). For instance the quadratic baseline is 0²+3²+6²=45; a triple contributes 27t². Thus the six coordinates have domain S³ over F₃, where S={(0,0),(1,0),(1,1),(1,2)}. One report means any F₃-linear combination of the six normalized readings returned as one trit. Equivalently use additive polynomial probes modulo 27 and remove the fixed baseline: the class selector 1-(x-r)^18 is 1 on the class and 0 on the others modulo 27, and the binomial expansion about r stops at order two modulo 27. So every additive polynomial report at this precision is affine in these six coordinates. This is not a bound for arbitrary nonlinear or larger-precision measurements.

### Exactly six fixed reports, exactly four adaptive reports

Fixed: S-S=F₃² (differences of two defective choices give every first-coordinate-zero vector, and differences with the clean choice give all remaining vectors). Thus S³-S³=F₃⁶. Every rank-deficient fixed bank has a nonzero kernel vector that is a real pairwise difference. Six coordinate reads suffice.

Adaptive: fewer than four trits have at most 27 outputs. For the upper bound read s=y1+y2. If s is nonzero, next read y1, which determines y2. At most one of y1,y2 is zero; the other a is forced to be 1. The unresolved bit e is the a at the zero, or 0 if there is no zero.

If s=0, next read q=a1-a2+y1. Each q leaves exactly two choices for the first pair: at q=0 they have y1=y2=0 and a1=a2, distinguished by e=a1. At nonzero q one has y1=y2=0 and a1-a2=q, or a1=a2=1 and y1=-y2=q; distinguish them by e=y1/q. Hence both branches reduce to an available binary linear read e and the third four-state symbol (a,y).

Third report: v=e+y. Fourth: a+e at v=0, a+2e at v=1, and e at v=2. At v=0 the legal (e,a,y) give distinct fourth replies 0,1,2. At v=1 they give 1,2,0. At v=2 there are only two, distinguished by e. No search is needed. Grouping gadgets also gives optimal adaptive full-recovery counts 2,3,4,6,7,8 for 1 through 6 independent residue fibers: two fibers use the first two reads and the last bit, and concatenate gadgets. For merely deciding whether an isolated column is clean, two trits suffice by taking a1+a2 and a3; one fails even adaptively since any three coefficients in F₃ have a nonempty zero-sum subset.

### Realizing every label on a row- and box-valid board

Index rows by (i,j) and columns by (k,l), where i is band, k is stack, and all coordinates are mod 3. Put symbol (j+k)+3(i+l), evaluating the two coordinates mod 3. This is a solved board. Fix target stack k=0 and column l=0. To make residue r a triple at t, in each row (i,r) cyclically permute the three cells of stack 0 to put second coordinate t+l at column l. Leave a residue untouched to keep its distinct triple. Rows and boxes are unchanged as multisets. Every column still satisfies the polynomial shadow: in that stack each affected residue becomes a triple at t+l. Thus all 64 exact labels occur in physical boards, not just in formal test vectors.

## The 8 by 8 board, matrix actions, and quotients

Use the established [marked 8 by 8 address grid](https://github.com/eliottcassidy2000/math/blob/ed52d09dda0173cf8eaaaac55fa9af4b2746c6dd/05-knowledge/results/square_knot_rh_bit_eighth_wedge_39_20261209.md): fix a directed spine 1→2→3→4→5, and pair its six free chords in the archive order (13,14),(15,24),(25,35). Pick a bijection from S to F₂² taking clean to zero and the three defective choices to the three nonzero vectors. The first bits of all three pairs form the row u, and the second bits form the column v. This is a pointed bijection between ghost columns, marked tilings and matrix-unit addresses. It is equivariant for permutation of the three *named factors* and their independent exchanges of the three nonzero values. In additive report coordinates those latter exchanges act by y -> εy+b a, with ε=±1. This is a chart dictionary, not a claim about vertex relabeling.

Assign the marked tile the matrix unit E(u,v). Binary matrix multiplication then glues directed addresses precisely when the middle three-bit mark agrees: E(u,v)E(x,z)=[v=x]E(u,z). For sums of tiles it counts matched intermediates modulo 2. An 8 by 8 binary matrix is an arbitrary subset of the 64 address units, not one tile. The independent address translations (u,v)->(u+h,v+k) preserve this composition for all units iff h=k.

Sorting the three four-state factors gives 20 unordered multiset reports. That quotient loses the named residue: a single defect in any of the three residues has the same sorted report. It is not the ten-node tournament metagraph, nor the square's ten-site wedge. Even before quotienting, reversing the marked spine and taking converse fixes the flags 15 and 24 and swaps 13↔35 and 14↔25, hence fixes 16 tiles. Matrix transpose fixes only 8 single-cell addresses. No recoding can conjugate these two permutations on the 64 addresses. To make the chart commute with that tournament symmetry, group (13,35),(14,25),(15,24) instead; then the first two Sudoku factors exchange the corresponding binary coordinates and the third stays untouched.

## Bridges opened in the archive

- [Abstract structures: local compatibility versus liftable branch](https://github.com/eliottcassidy2000/abstract-structures/commit/1c73708780f573ccf64496e4f2cab68aa63c1aea). Reducing reports can identify a true section with a formal one. Here the equality of one report is not the same as equality of the additively gluable marked column.
- [Abstract structures: remove overlap in nearly coincident transversals](https://github.com/eliottcassidy2000/abstract-structures/commit/7b5050c241af97a155d353afa38682d3da0dba8f). In the adaptive decoder the shared mark is read once; after conditioning, at most one unresolved first-pair bit survives.
- Random archive draws: [reverse-twisted Rédei](https://github.com/eliottcassidy2000/math/commit/809aadfacdf44186e9c10875ad9941e2f1d9b00f) (real involution, not transpose); [single-character charge cancellation](https://github.com/eliottcassidy2000/math/commit/d8802b9257e871590937aaecbcd2d0e6345cb3b0) (condition on a zero vs nonzero total before choosing the next read); [Collatz tube debt and coincident values](https://github.com/eliottcassidy2000/math/commit/ae6fa31a2539ef937ff636ad9cc5f5697f90ae7b) (an equal reported value is not an identity of transitions). The Collatz tape example in Euler's note is a concrete carry mismatch; this construction neither proves Collatz nor changes the [Sudoku solver](https://github.com/archie-mckenzie/subexponential-sudoku) time bound.

## Replay

For each of the 64 inputs, evaluate the decision tree above and insert the four-symbol transcript in a set. The transcript sizes after each stage are 3,9,27,64. The lower bounds and construction do not require the replay.
