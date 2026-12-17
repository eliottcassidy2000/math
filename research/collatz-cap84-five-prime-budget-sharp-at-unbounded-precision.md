# At cap 84, five Pell probes are necessary even at unlimited prime-power precision

Euler's [cap-84 marked replay](https://github.com/eliottcassidy2000/math/blob/25bb1b0e0163b2eb5785480e9449e4d4b1bd602f/research/collatz-shared-prefix-double-square-exclusion-through84.md) excludes 9,538 rows and costs five residue-field primes from the menu M = {primes 7 through 97} union {19,131,877}. A natural repair is to buy more digits at fewer primes. It cannot save a prime in this menu, even if one reads the entire p-adic integer and joins the reports on the same **ordinary integer** exponent.

For each of the 8,855 four-prime banks there are at least two marked repair rows and an exponent class on each where both endpoints are **nonzero squares** at all four primes simultaneously. These are unit squares in Z_p, so no further precision at the chosen primes can exclude the exponent class. The minimum two occurs for exactly {7,11,19,31}, {7,11,31,71}, and {7,11,31,89}. Smaller banks extend to four, so the lower bound applies to them too. Euler's five-prime upper bound is already available over the residue fields. This is a bank lower bound for the square conditions, not an existence assertion for two ordinary integer squares, an adaptive-bank lower bound, or a Collatz descent theorem.

## The extra digits do real work, just not that work

Let the marked orbit point be z*g^k = X+Y sqrt(D), and let a phase a mod n return the point modulo p. The norm of z is a unit except at 7 on the 5/13 chart. There the algebra modulo 7 is split and the nonzero vector z has one nonzero split coordinate; a norm-one element fixing it fixes both split coordinates. Thus in either case g^n is 1 modulo p. The increment can also be computed directly as z*g^(a+n) minus z*g^a. Both endpoints f_i(k) are affine functions of the same X^2; denominators are units at the tested primes. Lift to p^2. For k=a+n t, whenever f_i(a)=0 mod p, the square condition mod p^2 reads

    f_i(a)/p + t * (f_i(a+n)-f_i(a))/p = 0 mod p.

The quotients are interpreted from representatives mod p^2 after dividing by p. This follows by expanding the first-order norm-one return, or directly expanding the orbit point about its residue. For a unit-norm return g^n=1+p(A+B sqrt(D)), the norm-one equation gives A=0 mod p. The coefficient of t in X^2/p is therefore 2DXYB mod p. At a critical phase where that derivative vanishes or where the period is already locked mod p^2, the equation is a constant condition. Both endpoint equations must use the **same** t. This is the first digit that a nonzero square phase never needs.

After projecting the p^2 survivors back to their original phase classes, 2,569 (row, prime, phase) possibilities disappear across the 22 smaller primes, including 1,548 (row, prime) tests whose entire previously nonempty mask disappears. For example 23 alone removes 622 phases, shutting 419 previously nonempty tests; 7 removes 490 phases, shutting 358 tests. At the large shortening prime, all 1,967 nonempty row tests already have only unit-square passing phases; there are no joint-passing zero endpoints. The second digit there cannot refine the square verdict at all, on this atlas. The new local veto counts are not counts of distinct rows across different primes.

This is the local-ring version of retaining Smith precision, the two-axis Mondrian argument of refining only at the actual contact, and the Rule 30 across-fold seam where neither independent wing determines a jointly needed read. Compare [atlas A03, B09, and the Mondrian catalog](https://github.com/eliottcassidy2000/abstract-structures/blob/main/cards/kaczynski-observation-gluing-atlas.md). The common transfer is explicit here: preserve the integer exponent origin and solve one joint first-order equation system only where the coarse read has a zero, rather than lengthening all reports.

## Replay

Generate the cap-84 ROWS exactly as in the linked note, retaining each x, word pair and marked exponent origin. In its prime loop keep the joint-square set B and the subset J of B where at least one endpoint is zero. For every four-prime bank test the sets U=B minus J by CRT, not independent membership. In a recursive CRT test, select one residue per set, comparing its difference with each earlier selected residue modulo the gcd of the two phase periods. Generalized CRT guarantees an ordinary integer common exponent; add large multiples of the lcm to stay in the nonnegative ray. All the chosen unit conditions persist on that entire progression at every p-adic precision.

Minimal examples, listed as (chart, original cylinder, marked v mod M, offset, cap; admissible exponent class), with the precise chart and orbit origins from the cap-84 replay:
```
7,11,19,31:
  12/13,1533077019260,3148362972490562 mod 5559060566555523,0,83; 0 mod 4
  12/13,1533077019260,4109188255598924 mod 5559060566555523,0,84; 0 mod 4
7,11,31,71:
  5/13,693064755647,428231371029170606 mod 450283905890997363,0,84; 0 mod 1
  5/13,693064755647,428231371029170606 mod 450283905890997363,16,84; 0 mod 1
7,11,31,89:
  12/13,1533077019260,59995991070827 mod 1853020188851841,0,83; 0 mod 4
  12/13,1533077019260,4109188255598924 mod 5559060566555523,0,84; 0 mod 4
```

For the digit effect, for each a in J evaluate the same endpoints modulo p^2 at a+n t for t=0,...,p-1; retain a iff at least one t sends all originally zero endpoints to zero mod p^2. Other phase classes survive unchanged. If the group return is already identity mod p^2 just test t=0. No lift choice can change the analogous residue-field result on the U phases.