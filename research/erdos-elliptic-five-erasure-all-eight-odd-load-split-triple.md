# All-row XOR cannot fill the 26-lane five-erasure bank

The [last remaining 26-lane profile](https://github.com/eliottcassidy2000/math/blob/68cdeac5541107e97ff8d266d5a46ad871a2598a/research/gauss-elliptic-five-erasure-only-all-eight-at-26.md) has nine independent weight-eight names. In that profile the XOR of all names has weight **at most 24**. If all named pairs meet twice, its weight is **at most 20**. Both bounds follow from the named incidence board; no residual-code classification is needed. The unrestricted 26–27 bracket remains open.

## Exclude weight 26: a split block of a twofold triple system

Each nonzero lane has a load, the number of named rows containing it. Total load is 72. The pair-overlap budget is 72 too, because every named pair meets in at most two lanes. If the all-row XOR fills all 26 lanes, every load is odd. For odd d≥1,

    choose(d,2) ≥ 3(d−1)/2,

with equality at 1 and 3. The baseline summed cost is 69, and replacing a load by 5 or more adds at least four above this baseline. Consequently the board consists exactly of three singleton lanes and 23 triples. Write S for the three singleton names, distinct because lane columns are distinct.

Every name outside S contributes 16 pair incidences and has no missing intersection. Each name in S contributes 14, so it has deficit two. The three possible deficits within S are therefore all one. Every pair of S then lies in exactly one triple. Equivalently, glue the three singleton lanes into one triple S to obtain a twofold triple system on nine names; see [Chee–Royle](https://ymchee66.github.io/home/PDF/1rotTTS.pdf) for this design class. The argument below avoids enumerating these systems.

Let t be 1 if the triple S was already present, otherwise 0. The XOR of the three singleton names has weight 18+4t: those names contribute 24 incidences, share three pairs once, and share a triple t times. Its complement w is the XOR of the other six names and has weight 8−4t. If t=1, w weighs four and fails any projection off a named row.

If t=0, pick a name j outside S that is the third name in one of the triples containing a pair of S. Let a≥1 count triples through j with two names of S, and b count triples through j with one. Since j meets each of the three names in S twice, 2a+b=6. The weight-eight word w meets j in 8−b=2+2a sites (exactly the triples through j whose S-count is even). Its projection off j has weight at most four, contradicting the six required. This excludes all-odd lane loads. The all-row XOR is even-weight since all nine rows are even, so its weight is at most 24.

The construction reverses the all-row parity viewpoint in [the even-lane circuit ledger](https://github.com/eliottcassidy2000/math/blob/ea7bc67db6ec328dde92c4ea4b8eb772dfca18db/research/euler-elliptic-five-erasure-even-lane-circuit.md): rather than using the parity of a few even lanes, split a single triple into the three singleton lanes that explain the entire deficit.

## Saturation: exclude weights 24 and 22

With all pair overlaps two, the named span is self-orthogonal and doubly even. If the all-row XOR had weight 24, its complement would be a dual word of weight two because the all-ones vector is orthogonal to every even word. Such a dual word means two lane columns are identical. Thus weight 24 is impossible.

Weight 22 is impossible just by doubly-evenness. Weight 26 is already excluded above (also by doubly-evenness). Thus in the saturated case the largest remaining all-row XOR weight is 20.
