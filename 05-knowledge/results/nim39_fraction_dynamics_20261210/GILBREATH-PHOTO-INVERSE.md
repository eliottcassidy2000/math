# Recovering the prime gaps from the three-colour picture

**FINITE-EXACT.** Sample 159 columns and 50 rows of the supplied raster, excluding its coloured left border. Among nonnegative integer *half-gaps*, black means zero, white means one and orange means at least two. Under that reading the pixels allow **2,609,161,632 different top rows**. Starting the prime walk at 3 and forbidding proper multiples of 3, 5 and 7 leaves exactly one top row. Its endpoint is 947. Every proper subcollection of these three primes leaves several possibilities. No height bound or initial prime list is an input to the decoding.

## What the pictures show

The sampled centres in the 1862 by 585 PNG have pixel coordinates round(18+11.61j), round(8+11.61t), counting from zero. Use orange if red minus green exceeds 55, otherwise black if green is below 128 and white otherwise. The first row is the even gap sequence starting at 3→5. A separate sieve and 49 forward absolute differences agree with **all 7,950** readings. Heights 4 through 20 in the original gap row share the orange category. The last orange half-gap in this rectangle has value 2 at (t,j)=(13,96). All 36 remaining sampled rows have literal raw values 0 or 2. The next update on a pair in this sector is XOR on dividing by two. The rightmost column has an unobserved neighbor, so continuation from that single visible rectangle loses one guaranteed column per tick.

In the handwritten triangle the primes 3,5,7 generate two equal gaps and their zero. The displayed raw gap row is 1,2,2,4,2,4,2,4. Its next row is 1,0,2,2,2,2,2; the next is 1,2,0,0,0,0. The block shrinks against its finite right boundary. The next prime 29 introduces a gap of six. The finite handwriting and the longer raster agree in their common cone.

## All 505 orange parities are already visible indirectly

At each face the three normalized bits sum to zero modulo two. If any two are known then the third is determined, in either time direction. Starting only with the black and white heights, parallel applications recover the 505 unknown orange parities in fifteen rounds. The numbers of newly recovered bits are 130,97,83,55,42,29,22,16,9,10,3,3,3,2,1. Thus the apparent orange overwriting still retains the *entire* additive cellular automaton, including the raw gaps modulo four. Even that full binary information admits billions of different integer top rows.

## Inverse constraints and the small-prime test

Inside the observed rectangle each triangular face with top entries x,y and bottom entry z imposes z=|x−y|. All three satisfy triangle inequalities. Give black and white their exact values, set the upper bounds at every orange site to infinity, and repeatedly replace each bound by the smaller of itself and the sum of the other two bounds on any incident face. The largest resulting bound is 25 half-units. Restrict the remaining ranges by enumerating allowed triples and repeatedly deleting values that occur in none. This fixes 7,892 of the 7,950 heights. The 58 remaining sites split into nine components when sites still coupled by a face are joined. Enumerating locally in each component gives the independent completion counts

    3, 2, 2, 34, 3, 7, 6921, 44, 4.

Their product counts 10,436,646,528 whole rectangles. The last factor affects only hidden heights in the right boundary below the first row. Projecting onto the top gives 2,609,161,632 distinct positive gap rows. This is exhaustive because every removed value violated a necessary equation, remaining faces are checked in each terminal assignment, and separate components share only fixed entries.

For each remaining top word h, form the running positions 3, 3+2h₀, 3+2h₀+2h₁, and so on. Discard words visiting a proper multiple of a prime in the selected wheel. A block can receive the ending position of its predecessor as its input; a table of counts by current position counts all continuations exactly.

| Allowed wheel tests | Number of distinct top rows left |
|---|---:|
| None | 2,609,161,632 |
| 3 | 70 |
| 5 | 3,420 |
| 7 | 11,832 |
| 3,5 | 4 |
| 3,7 | 10 |
| 5,7 | 8 |
| 3,5,7 | 1 |

With 3 and 5 the four walks end at 947, 959 (twice) and 1139. Number the initial 3 as position zero. The two walks ending at 959 violate the 7-test only at position 159. The walk ending at 1139 violates it only at position 157. Thus, given the 3 and 5 tests throughout, precisely those two 7-tests are necessary and together sufficient. Even all other 7-tests combined cannot replace either one. The remaining walk under all three tests is the prime walk, as independently verified afterwards. The four possible interiors on the right still project to that same top row. In other samples a finite wheel may accept composite positions. This result identifies this photograph's top row in its stated universe.

The exact endpoint alone gives much less information. With no intermediate prime tests, the same photograph admits 192 endpoints and 17,614 paths ending at exactly 947. Knowing just its final residue 947 modulo 105 admits 36,283,475 paths. The [mixed-modulus interval result](../../../research/gilbreath-diamond-wheel-interval-boundary-graph.md) measures residues of sums on an unsieved binary family. The transfer here takes each half-gap to a change of position and tests the intermediate positions themselves for proper divisors. The two minimal 7-tests locate where that positional information acts on this particular photograph.

An independent way to specify the true top row uses exactly fifteen extra exact height readings, if only top-row readings are allowed and no wheel condition is used. One smallest set has column indices 20,36,65,70,73,76,83,91,123,124,125,129,132,155,157. In each independent component the chosen sites must meet the difference support of every alternative top word. Enumerating these finite hitting sets gives component minima 1,1,1,3,1,1,5,2; independence makes their sum sharp. This is a certificate for the actual word, rather than a worst-case adaptive identification cost over every possible word.

The power of 3 here has a concrete state interpretation. Beyond 3 the two allowed residue states are +1 and −1. A raw gap divisible by three leaves the state unchanged. Every other gap must exchange the two states, so the successive nonzero gap residues must alternate in sign. The boundary one of Gilbreath's conjecture is a different assertion involving every depth of the infinite sequence.

Run `python3 05-knowledge/results/nim39_fraction_dynamics_20261210/gilbreath_photo_decoder.py`. Use `--image /path/to/image.png` to also re-extract the [stored palette](gilbreath_photo_palette.txt) from the original pixel values. The [checker](gilbreath_photo_decoder.py) requires only the standard library unless reading the original PNG.
