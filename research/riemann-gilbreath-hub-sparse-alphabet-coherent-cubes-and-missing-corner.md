# Sparse hub alphabets: coherent faces, but one missing cube corner

Within the [minimum-alphabet survivors at depths eight through ten](https://github.com/eliottcassidy2000/math/blob/44ff5d50d66f78de902eac745f1b1774a14c53e6/research/heraclitus-gilbreath-hub-minimum-alphabet-and-period.md), fix the alphabet on a whole candidate box of tapes. A box is **coherent** if each prime can use a single start phase across all its corners. A box whose corners all survive need not be assumed coherent; it is checked separately here.

- Eight returns, two types: exactly two nontrivial boxes, both edges varying return eight. They use alphabets {61,107} and {68,100}, and both are coherent.
- Nine returns, two types: the unique tape is a singleton.
- Ten returns, three types: 25 tapes in eight fixed-alphabet fibers. Their 22 Hamming edges and all five square subboxes are coherent. There is no complete three-dimensional box. The square list, with return slots one-based, is
```
{17,32,75}: slots {3,7}, {3,8}, {7,8}
{17,68,75}: slots {3,7}
{3,68,87}:  slots {3,8}
```

## One prime gives a literal OR read

The {17,32,75} fiber consists of seven corners of the candidate cube
```
(17,75, A,32,75,75, B,C,17,32)
A in {17,75}, B in {17,32}, C in {17,75}.
```
Only (A,B,C)=(17,32,17) fails, and it fails **exactly prime 397** in the full bank. At that prime the fixed coordinates leave just three nonempty phase menus:
```
phase 93:   A and B free; C=75
phase 319:  B and C free; A=75
phase 337:  A and C free; B=17
```
Thus prime 397 implements the three-way OR of those signed digit tests on actual named choices. Each square face certifies one of its alternatives and its own common phase; a single prime cannot use one phase for the whole candidate cube. Unlike the abstract [pair-invisible ternary menu obstruction](riemann-gilbreath-three-digit-pair-invisible-five-position-obstructions.md), this OR is verified in the actual cap-291 phase bank.

## Replay

Record the completed tapes in Heraclitus's pinned alphabet search (push W.slice() when k===d). Group by exact distinct alphabet. In a group of at most seven tapes, enumerate nonempty subsets. For each subset take its projections onto the return slots; it is a Cartesian box iff the product of their cardinalities equals the number of tapes in the subset. To check common phases, for every prime OR over its phase rows and require one row whose word list contains each whole projection in the corresponding slot. Equivalently AND all the word-acceptance masks over every permitted word in every slot. The two tests are independent in the replay.

For the missing corner, union the actual endpoint offsets O[word]+60060j and list individually permissible primes p≤1801 at which this union covers every class. The result is {397}. To recover the three menus, loop r=0,…,396 and intersect each slot's proposed word alternatives with those whose full endpoints avoid −r−60060j mod 397. Discard any row with an empty slot. This is an endpoint wheel result, not prime realization.
