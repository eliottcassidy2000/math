# Cap-three prime packets cool by row four: a sharp Pascal proof

Every consecutive-prime packet starting above 5 and having positive half-gaps at most 3 is binary by row **four**, no matter how many gaps the packet contains. Four is sharp on actual primes: 47,53,59,61,67 has half-gaps (3,3,1,3), and its row-three value is 2. This theorem concerns local capped packets. It needs only the arithmetic of primes 3 and 5 and a parity identity, not a search over the whole wheel. It analytically complements [Gauss's cap/depth automaton](https://github.com/eliottcassidy2000/math/blob/9f51a71c014262fa6414fee68040e19c86ac65ee/research/gauss-gilbreath-cap-shallow-binary-depth-wheel-maxima.md) and is separate from [the cap-six finite cooling program](https://github.com/eliottcassidy2000/math/blob/main/research/littlewood-gilbreath-ternary-cooling-persistent-one-barrier.md).

## Exact extreme-value cone

On a nonnegative tape with all entries at most m, an iterated absolute-difference cell can equal m only if its entire input cone is in {0,m}. Conversely it equals m on such a cone iff the corresponding Pascal XOR is one. For necessity, induct on depth. To output m the two children must be m and zero in either order. The m child's cone contains all but the opposite outermost input, and is contained in {0,m} by induction. When computing the zero child, only one input could now be nonzero mod m, and it is at an end of that child's cone. The unique boundary path carries its residue up to sign: all other inputs along that path are multiples of m and integer absolute subtraction changes at most the sign. The value zero at the top forces the last input to be a multiple of m as well. On a {0,m} cone, divide by m to obtain the binary recurrence and apply Pascal.

In particular, on raw half-gaps in [1,B], a depth-k cell (k≥1) equals B−1 exactly when its raw cone lies in {1,B} and the k-th Pascal XOR of their B-indicators is one. Indeed the first layer is bounded by B−1. For its inner cone to lie in {0,B−1}, all consecutive raw entries in the relevant window must be congruent modulo B−1. They then are either in {1,B} or form a constant intermediate word (which produces zero). For {1,B}, its first layer divided by B−1 is the first binary difference of the indicator, giving the stated depth-k test.

## How primes kill the extreme

Take B=3. A word using only gaps 1 and 3 cannot contain two 1s: the gap 3 leaves prime residues modulo 3 unchanged and a gap 1 moves them by 2, so two such moves visit residue zero somewhere among the marked sites. Likewise four successive 3-gaps would give five prime sites in an arithmetic progression of step 6 and force a multiple of 5. Hence the only possible mixed cones of that sort are 3^a,1,3^b with a,b≤3. For depth four there are five raw entries; the unique 1 is internal. The row-four stencil keeps just the two endpoints, both 3, and their XOR vanishes. Thus row four is binary and every later row is binary as well.

In fact the full list of possible height-2 cones above 5 is explicit: at depth 1 the raw words are 13,31; at depth 2 they are 133,331; at depth 3 they are 1333,3133,3313,3331. Every listed word occurs on consecutive primes:
```
13 : 29 31 37
31 : 23 29 31
133 : 149 151 157 163
331 : 47 53 59 61
1333 : 3299 3301 3307 3313 3319
3133 : 593 599 601 607 613
3313 : 47 53 59 61 67
3331 : 251 257 263 269 271
```
To check these small witnesses, trial divide the displayed entries and every intervening integer by primes up to its square root. The completeness of the word list follows from the cone test and Pascal coefficients at depths one through three, not from a finite prime scan.

## Extension to larger caps divisible by three

For any B divisible by 3, take the least odd prime q not dividing B, and let K be the least power of two at least q−1. In any capped packet of primes above q, every row-K entry is **at most B−2**. The extreme cone must use {1,B}. Again there is at most one gap 1 by the mod-3 test, and a run of B has length at most q−2 because q marked prime sites with fixed step 2B cover every residue mod q. At length K+1 any lone 1 must therefore be internal, and the row-K Pascal XOR reads only the endpoints. This removes the top remaining amplitude at a depth fixed by the first missing prime factor of B. For B>3 this does not yet give binary entry; removing one amplitude does not freely reset the arithmetic description of the deeper row.
