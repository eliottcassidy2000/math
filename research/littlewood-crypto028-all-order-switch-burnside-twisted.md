# 028: Complete tournament switching Burnside cycle-type obstruction, all orders

Scope: [000028-ekem-from-code-equivalence](https://github.com/anthropics/crypto-notes/tree/a9d52cd52f439085d5bcb306a8c318cd258878e9/notes/000028-ekem-from-code-equivalence) is cryptographic; manifest only inspected. Independent finite orientation geometry extending [027](https://github.com/eliottcassidy2000/math/commit/31e31468115c80ee790ab91c775ee849550d292d).

At any n>=2, a permutation fixes a labeled tournament switching class if and only if its vertex cycles all have the SAME 2-adic valuation v. Writing k for number of cycles and O=sum floor(l_i/2)+sum gcd(l_i,l_j) for number of edge orbits, its fixed class count is 2^(O-k+1) if v=0, 2^(O-k) otherwise.

More: composing with converse fixes a class iff either (i) all cycles are even and have the same 2-adic valuation, or (ii) there are one or two singleton cycles, with every other cycle length exactly 2 mod4. In (i) the count is 2^(O-k), in (ii) it is 2^(O-k+1).

## Proof by named orbit sums

A class is fixed iff some cut switch s in F2^n/<1> compensates the permuted orientation. For any compatible s, there are exactly 2^O tournaments realizing the equation; for a given tournament the compensating switch is unique. Divide aggregate (T,s) count by 2^(n-1), the size of each labeled switch orbit.

Let S_i be the sum of switch labels on cycle i. Over an ordinary within-cycle edge orbit of length l_i the total switch effect is zero. An antipodal edge orbit of an even cycle has length l_i/2 and swaps endpoints on return; its switch effect is S_i, so requires S_i=1. Between cycles of lengths a,b, gcd g, the compatibility equation is (b/g)S_i+(a/g)S_j=0. All odd cycles force common S. An odd with even cycle forces S_even=0, impossible. Two unequal positive 2-adic valuations force the higher-valuation cycle's S to vanish, impossible. If all even valuations coincide, all S=1 is consistent. In the odd case there are 2^(n-k) switch classes (two common sums then divide by two); in the even case 2^(n-k-1) (the fixed sums are unchanged by global complement).

For converse, add edge orbit length modulo2 to the required switch effect. Ordinary within-cycle orbits preclude odd cycle lengths >=3. Antipodal even cycles now require S_i=1+(l_i/2 mod2); different even valuations again force the higher S to vanish, impossible. Between an even cycle and singleton, S_even=0, requiring valuation1. Two singleton sums must be opposite; three are impossible. For all-even consistent types there are 2^(n-k-1) switch classes, while for 1 or 2 singletons there are 2^(n-k). This proves both formulas.

## Integer partition sums

Multiply fixed counts by n!/Z(lambda), sum over partitions, then divide by n!. Twisted Burnside counts self-converse classes. Exact values:

| n | classes | self-converse |
|---|---:|---:|
| 2 | 1 | 1 |
| 3 | 1 | 1 |
| 4 | 2 | 2 |
| 5 | 2 | 2 |
| 6 | 6 | 6 |
| 7 | 12 | 12 |
| 8 | 79 | 59 |
| 9 | 792 | 176 |
| 10 | 19576 | 1656 |
| 11 | 886288 | 8784 |
| 12 | 75369960 | 163448 |
| 13 | 11856006240 | 1492288 |
| 14 | 3467430423264 | 54548640 |
| 15 | 1893448825054528 | 872687552 |
| 16 | 1938818712501985736 | 62830404232 |
| 17 | 3737086626658278741376 | 1787154671104 |
| 18 | 13606268915761294708760704 | 254171853290880 |
| 19 | 93863103860384959101157737728 | 13013584213369088 |
| 20 | 1230282083054396291607544617566336 | 3664623616270099840 |

At n=8 the first even-order split is 59 self-converse and 10 pairs. At n=6 all six classes are self-converse, but this is not the automorphism-tower exception of S6. Permutations with cycles (2,4) cannot fix any switching class, whereas (2,2,2) can. The exact seam is the common 2-adic valuation, not simply evenness. This is an explicit recursive symmetry constraint on the labeled staircase, not the full ordinary unlabeled tournament sequence.

## Bridges
The earlier odd/even metagraph, Bott-periodicity octal type and CRT common-sign wall all distinguish simultaneous phase compatibility from independent cycle data. The peer's central Krawtchouk parity verifier similarly keeps a named parity mixture rather than a bare even/odd label. Two-adic valuations of cycle sizes provide an exact analogue of shared height registers in the finite absolute-shtuka model. No equivalence of conjectures or cryptographic application is claimed.
