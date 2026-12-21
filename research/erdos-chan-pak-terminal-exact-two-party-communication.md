# An exact communication obstruction for the Chan–Pak terminal cut

The [proposed Tate divisor proof](https://github.com/openai/math/tree/main/preprints/The-Tate-conjecture-for-divisors-in-positive-characteristic-December-19-2026) describes a geometric counterexample producing a two-message protocol that beats a communication lower bound. Its [formalization scope](https://github.com/openai/math/blob/main/lean/docs/386.md) distinguishes the surface comparator from the broader manuscript claim. We use the proof pattern here, not a theorem from the Tate manuscript: say exactly who has each input, which inputs are promised, who outputs, and what the transcript must accomplish.

## The tournament game

Alice holds the full centered terminal register (a,b,c0,c1) modulo two. Bob holds a reduced-chain word w of known width n, and must output F(w)=a Q(w)+b floor(w/2)+c_(w mod 2) modulo two. This uses the [four-coordinate integral readout](https://github.com/eliottcassidy2000/math/blob/765d52b045cc9e72c3211d043621e2fe5add0cdd/research/hadamard-chan-pak-terminal-four-consecutive-probes.md); centering is done over the integers *before* passing mod two. All 16 registers are permitted in this game. Protocols are deterministic and exact, can interact, and are charged for worst-case total bits; Bob's local output is free.

The exact costs are **three bits at width three; four bits at every width at least four**. In one-way communication from Alice, four bits are necessary and sufficient at every width n≥3. Neither conclusion asserts that the whole register alphabet is realized by actual tournaments.

## A pigeonhole bound that survives interaction

For any Boolean communication problem, a deterministic protocol with at most two bits and Bob output can have at most four distinct Alice rows (functions of Bob's input). If Alice sends first, on each of the two branches at most one bit remains, which can distinguish at most two Alice rows. If Bob sends first, his bit partitions the queries; within each part at most two restricted row types are possible, and the full row is determined by the pair of restricted types. This proof allows early stopping and either speaker to send the last bit. With only one bit the same argument gives at most two rows.

The terminal query coefficient vectors all lie in the affine hyperplane c0+c1=1 (here the coordinates refer to query coefficients, not Alice's data). Any three distinct such vectors are linearly independent over F2: no one is zero, no two agree, and three sum to a vector of affine test value one. Hadamard's four aligned probes are unimodular, so the entire menu distinguishes all 16 Alice rows, and four one-way bits are sharp.

Suppose a three-bit interactive protocol exists at width n≥4. If Alice sends first, some branch retains at least eight distinct rows, but two bits can distinguish at most four. If Bob sends first, some branch retains at least three distinct query vectors because there are at least six. Their rank is three, so the restricted submatrix still has at least eight distinct rows; again two bits cannot work. Four bits suffice by sending the register.

At n=3 exactly four queries occur and are independent. Bob can specify a pair of queries with one bit, and Alice can report both answers in that pair with two bits. Two bits cannot work: an Alice-first branch retains at least eight rows, and a Bob-first branch retains at least two independent queries and hence four rows with only one bit to go.

## Why the menu changes with width

Modulo two only inversion distances one and two enter Q. The query masks at widths three and four can be listed explicitly:
```
n=3: 4,6,9,10
n=4: 4,5,6,8,10,11
```
The mask bits are ordered (a,b,c0,c1). For n≥5 fix the last two bits u,v. Varying the next bit t changes Q by u XOR v XOR bit3 XOR bit4, with bit0 the final bit. At n=5 bit4 is the leading one and bit3 is free; at larger widths bit3 is still free. Choose bit3 so the coefficient of t is one. Thus both Q parities occur for every u,v, making all eight affine queries available.

## Where a true obstruction to a conjecture would begin

A proposed summary of a terminal carrier has to work *before* the test context is supplied. Two registers with different rows cannot share a one-way transcript. Conversely, restricting Alice to realizable tournament signatures can shrink that distinct-row count: the 16-row argument cannot then be used without a realizability certificate. The next useful Chan–Pak target is to construct a rich actual signature family, or identify a genuine invariant that excludes some signatures. This finite model establishes the resource lower bound but supplies neither of those geometric/combinatorial reductions.
