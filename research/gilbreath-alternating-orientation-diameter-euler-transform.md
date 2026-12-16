# The worst orientation span is a binomial transform of up/down permutations

The [exact integer diameter calculation](https://github.com/eliottcassidy2000/math/blob/73ae7fca45d7bd8a8b707582308824094a38b41f/research/gilbreath-integer-orientation-word-exact-diameter-extremizers.md) identifies alternating directions as the unique worst word up to reflection. Its optimal diameter at d+1 labels is

    D_d = sum_(j=1)^d binom(d,j) E_j,

where E_j is the number of alternating permutations on j letters (either starting direction; E_1=1). This gives for example D_5=76 and D_8=6663. In the classic secant–tangent convention for E_j the exponential generating function is exp(z)(sec(z)+tan(z)−1).

## Why the binomial transform occurs

Integrate upward from the top of the difference triangle with all row minima one. In the worst word, each nonconstant reconstruction step adds the prefix sums of the reverse-sorted previous row to a row of ones. Split this linear recurrence into the contribution from the length-l row of ones injected at each step l=1,…,d.

For that contribution, ignore all subsequent injected ones and keep only the homogeneous prefix/suffix summation. This is precisely the rank recurrence for permutations where the last d−l comparisons alternate: when appending a new last rank i, the previous last rank must be one of the i−1 smaller ranks for an upward comparison, or one of the larger surviving ranks for a downward comparison. On permutations of length l with no comparison yet imposed, every last rank occurs (l−1)! times, so the length-l ones give the permutation counts divided by (l−1)!.

Those d−l comparisons constrain only the trailing j=d−l+1 letters. Choose their symbols in binom(d,j) ways and put them in E_j alternating orders. The other l−1 symbols are arbitrary, supplying the canceling factor (l−1)!. Thus the contribution to the sum of the bottom row is exactly binom(d,j)E_j. Sum over all injected rows.

This measures the minimum diameter of a single integer block realizing the alternating comparison word. It is not the diameter of a deletion-invariant catalogue, nor a statement about realizability by consecutive primes.
