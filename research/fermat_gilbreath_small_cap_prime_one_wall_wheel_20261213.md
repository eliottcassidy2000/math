# A small-cap prime wheel obstructs long all-one cooling walls

[Binary cooling transport](https://github.com/eliottcassidy2000/math/commit/e5e732db07d57a93bf7cbc533ef6d8a76995f12a) would benefit from sustained binary drivers. [Capped constant-wall fibers](https://github.com/eliottcassidy2000/math/commit/14cde3f65cd176d4515efad9c869fddb61d84dd9) describe the abstract inverse. Here is an actual prime obstruction for a particularly simple driver placed **at the top**. It makes no claim about starts deep inside the array or mixed binary drives.

Suppose a finite block of positive half-gaps beginning at an odd prime has an all-one left wall through its full depth. Its first half-gap is 1 and all later ones are even by Pascal inversion. With top cap H, its raw prime gaps are therefore (2,4d₁,...,4d_s) with 1≤d_i≤L=floor(H/2). Moreover the quotient word d has a binary left wall: the differences of the even suffix are twice its differences, and the preceding wall's 1 survives each comparison iff that even contact has height 0 or 2. Since d is positive its first entry must be 1 when nonempty. This condition is both necessary and sufficient.

For an odd squarefree wheel Q, set x≡p₁/4 mod Q for the first prime p₁ after the gap 2. The preceding prime has normalized residue x−1/2. All subsequent residues in the normalized path must be units and increments lie in [1,L]. If Q is the product of any L distinct odd primes exceeding no prime in the block, CRT gives L consecutive nonunits: assign a different divisor to each successive site. Hence no walk crosses that gap, and the wheel search is finite. Keep the right diagonal of d while appending each step; a new step is accepted iff the newly computed apex is binary. This is not an independence assumption.

## Exact cap 4 and 5

Take Q=15 and L=2. To allow a nonempty quotient, x, x−8, and x+1 must all be units. The only starting residues are x=1,4,7. Their longest possible increasing unit paths of steps 1 or 2 are (1,2,4), (4), and (7,8), respectively, permitting continuation with first step 1 only in the first and last cases; x=4 is harmless if listed before imposing x+1. Equivalently impose x,x−8 are units first, yielding exactly these three residues. Thus after the initial raw 2, at most two raw gaps fit. **The all-one wall has length at most three for consecutive primes starting above 5 under either cap 4 or cap 5.** This is sharp: 1997,1999,2003,2011 are consecutive primes and give half-gaps (1,2,4).

## Cap 6 and 7

With L=3 and Q=105 the same finite walk test gives length at most 18. The unique maximizing wheel path (at its actual normalized start x=61) has quotient steps
```
1,2,3,1,3,2,1,2,3,3,1,3,2,1,3,2,3.
```
The 19 prime offsets including the leading endpoint are (0,2,6,14,26,30,42,50,54,62,74,86,90,102,110,114,126,134,146). These also miss a residue modulo each of 11,13,17,19; larger primes cannot veto a 19-site tuple. So under the prime-tuple form of Dickson this maximum is attained by consecutive primes, after pre-sieving each unwanted position with a different prime exceeding the whole span. A direct sieve below eight million instead finds a longest example of length 7, on
156677,156679,156683,156691,156703,156707,156719,156727.
This is only a finite witness and a prefix maximum.

## Reproduction

For each residue x mod Q with x, x−(Q+1)/2 units, start the quotient with d₁=1 if x+1 is a unit. From walk position y and current right diagonal E of the quotient triangle, try positive d≤L with y+d a unit. Set E'₀=d and E'_(t+1)=|E_t−E'_t|. Retain the extension only if its last E' entry is 0 or 1. The wall length is one plus the number of chosen quotient steps, including the leading half-gap 1. With L=3,Q=105 this visits 126 nonempty quotient prefixes, and reaches 18 exactly once. For the prime census, sieve [2,8000000) and run the same right-diagonal recurrence directly on actual prime gap ratios d_i after each raw initial gap 2. The D recurrence operates on the entire relevant row, so cap4/5 or cap6/7 refers to all the top inputs of the observed block.
