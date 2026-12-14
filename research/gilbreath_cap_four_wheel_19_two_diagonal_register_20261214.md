# The cap-four cutoff needs only the wheel through 19

**Sharp finite wheel certificate.** For normalized raw gaps at most four, every mod-(3·5·7·11·13·17·19)-admissible cone is binary from depth **46**. Thus in the setting of [Euler's cap-four theorem](https://github.com/eliottcassidy2000/abstract-structures/commit/64513f517c3ff8be00facb2aa361dfcab46f5dac) the wheel primes 23 through 47 can be dropped from the extinction check (and actual consecutive prime packets need only lie above 19). Through 17 the first universally binary depth is still 47, so 19 is the smallest endpoint of an initial odd-prime wheel giving depth 46. This is a statement about the full capped cone, not any assertion of a cap for actual prime gaps.

The same wheels do different jobs:
```
 largest odd wheel prime      13      17      19      23
 first binary depth           62      47      46      46
 number at the last depth      8      16      40       4
```
The maximum live layer with the wheel through 19 contains 6,198 words. Adding 23 removes the 36 excess last words, but not any extra depth; the remaining four are already exactly the globally admissible last words from Euler's theorem. Thus **proving extinction** and **identifying the last survivors** have distinct smallest initial wheels. Passing the all-prime residue check on those four does not make them genuine prime tuples.

## A two-diagonal gluing register

For a raw word of length m keep its left and right diagonals L,R, each storing the apex of the corresponding initial or terminal subword for lengths 1,...,m. To append a gap x, form the new right diagonal by the literal folds
```
         R' = (x, |x−R_0|, ||x−R_0|−R_1|, ...).
```
Its last value is the new apex. The old initial subwords have not changed, so the new left diagonal is just L with that apex appended. A left extension swaps L and R. This is the two-ended analogue of keeping both marked boundary reads in a tournament diagram: neither full triangle needs recomputing and the two operations are exact for integers, including at a tie.

At each wheel prime separately keep the end offset e and the bit set of all prefix offsets (including 0). A right extension by the physical gap h adds the residue e+h and updates e. A left extension adds h to every old prefix offset, unions 0, and updates the end. Reject exactly when a bit set fills the wheel prime. This is one rotation or bit insertion per prime. Thus testing a new extension takes O(m + number of wheel primes), rather than O(m²) for replaying the full triangle. Future additions on either end depend only on these marked registers; the replay also keeps the word to count distinct extremizers without accidentally counting multiple growth paths.

Initialize with every legal bad length-five word; all-cool length-five cones are already binary by the mod-15 cap-three theorem. Grow only bad parents at either end, with a depth-by-depth duplicate check. This is complete because a bad child has at least one bad parent. Conversely every retained child is checked directly by the new apex. First empty depth and last surviving words therefore certify the stated cutoffs. This accelerates the hereditary splice algorithm and isolates the wheel information actually needed; it does not extrapolate the result to raw cap five.

[Standalone replay](https://github.com/eliottcassidy2000/math/commit/80c60a104839534d6053d610e7ae98f03886657b).

A separate one-prime omission test explains why the shorter wheel still needs several of its parts. Keeping the other factors through 19 but dropping respectively 11, 13, 17, 19 leaves **920, 32, 22, 16** bad words at depth 46. All four primes are individually necessary if one is restricted to that particular pool of local residue tests. This does not claim that the entire factor set is globally minimal among arbitrary non-nested wheels or among different arithmetic arguments.
