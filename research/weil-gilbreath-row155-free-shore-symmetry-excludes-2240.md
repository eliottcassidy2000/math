# Full symmetry of the six free words is impossible at distance 2,240

The [repetition-free uniform upper bound](https://github.com/eliottcassidy2000/math/blob/785a89b5639578f3c3b94db4f4fc370a5ae8b612/research/weil-gilbreath-row155-distinct-uniform-four-pair-capacity.md) is 2,240. [Integer orbit totals](https://github.com/eliottcassidy2000/math/blob/286da76c537df6af53c8f00fefce05a1b53b39a8/research/littlewood-gilbreath-row155-integer-orbit-profile-at-2240.md) do attain that value after averaging. But an actual 2,240-design cannot be invariant under all permutations of the six free words. The obstruction is a four-pair congruence mod 5, not an infeasibility report from a solver. The unrestricted ceiling is still open.

Use the standard seven class key A,B,X,Y,L,R,F, with six free words in F; normalize by global complement and the shore exchange. If a bank is S₆-invariant on F then its total in type K must be divisible by binom(6,f_K), where f_K is the final digit of the key (complement replaces f_K by 6−f_K). This follows by fixing all bits outside F and taking a whole orbit of free subsets. The same argument works for any induced group on F that is transitive on the subsets of each given cardinality.

## The scarce types leave only two cases

The [four-pair fractional certificate](https://github.com/eliottcassidy2000/math/blob/785a89b5639578f3c3b94db4f4fc370a5ae8b612/research/weil-gilbreath-row155-distinct-uniform-four-pair-capacity.md) has these nonzero per-cut charges after averaging relative to the 20 types:
```
0000226  -8  9
0011134  15  90
0011332  30  15
0101233  15  240
0200026  -15  6
0211114  8  135
0211132  23  90
0211330  38  1
```
Its deficit at 2,240 is exactly 8,588−2·4,256=76 charge units. A negative type pays on including a cut, a positive type on omitting one. For the five positive types other than 0211330, one omission respecting free-word symmetry costs at least 8·15>76. Thus all those types are full. Let a,h be the included counts in types 0000226,0200026, and g the number omitted from 0211330. The charge equation is 8a+15h+38g=76 with g∈{0,1}; its only nonnegative solutions are (2,4,0) and (1,2,1).

## Four pair rows eliminate both cases

The 12 zero-charge types occur in the order below. Write their selected counts as binom(6,f_K) times integer unknowns x_K.
```
0011116 0101035 0101215 0200224 2000026 2000224 2011114 2011132 2011330 2101015 2101033 2101213
```
For each selected pair (i,j), sum its separation equation over its full pair orbit, divide by the pair-orbit size, and clear denominators by L. In each row, the first 12 entries are the coefficients of x_K and the last two are the right sides in the two charged cases:
```
(1,0)   L=1   0 3 3 10 1 10 5 10 1 3 10 10 1968 1972
(2,0)   L=2   2 6 6 0 1 15 15 15 1 6 20 20 3578 3580
(6,2)   L=6   2 18 18 60 3 45 45 45 3 18 60 60 11138 11152
(8,0)   L=1   0 6 6 0 0 0 0 0 0 6 20 20 2000 2000
```
These counts need only the 6,004 legal masks: for a type of inventory N with a_ij separating the indicated pair, its average contribution per selected mask is a_ij/N. In the table the multiplier on each unknown is therefore L·a_ij·binom(6,f_K)/N, and the right side is L times 2,240 minus the contributions of already selected charged types.

Take 2 times the first row, plus the second, minus the third, plus the fourth, reducing modulo 5. Every one of the 12 left coefficients vanishes, while the two right-hand values are 1 and 2. This proves impossibility. Like the [independent order-three symmetry obstruction](https://github.com/eliottcassidy2000/math/blob/b16cb5f8a4d4e03c242d4ea31145cd4d3ef11622/research/littlewood-gilbreath-row155-order-three-symmetry-forces-120-clock.md), this guides the choice of smaller symmetries for physical construction; it does not weaken the ordinary 2,240 test with no symmetry imposed. The [new four-unit inventory](https://github.com/eliottcassidy2000/math/blob/2e74f6d55049118c853c7395366736ab73853be7/research/nemenyi-gilbreath-row155-uniform-ceiling-forced-cut-inventory.md) is compatible: it is another description of the scarce cuts, before enforcing free-shore binomial divisibility.
