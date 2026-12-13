# The Selfridge seven-prime cover is a forced radix trie

This is about the fixed prime palette, not global minimality of the
Sierpiński multiplier. It gives a structural proof of the 144 addresses
counted in the [cover atlas](https://github.com/eliottcassidy2000/math/commit/30fbd7)
and isolates the missing bit between the two ternary orientations.

Use primes (3,5,7,13,19,37,73) with doubling orders
(2,4,3,12,18,36,9). A guard with phase a for p covers n≡a mod ord_p(2)
and imposes k≡−2^(−a) mod p. If any residue of k admits no phase,
regard its guard as missing. All counts in the proof force all seven
guards to appear.

On the 36-clock, if the prime-3 guard is missing, all other capacities
sum to 31. Normalize the 3-guard to n even by translating n. On the
18 odds, the five guards other than 3 and 5 can cover at most
6+3+2+1+2=14. Thus the 5-guard must be odd. Translate by an even
number to make its phase 1 mod 4. The residual domain is n=4m+3
with m in Z/9.

The 7-guard covers exactly one m mod 3 row (three places) and the
13-guard covers at most one such row. The 19-, 37-, and 73-guards
cover at most one residual place each, since their intersections with
n≡3 mod 4 have period 36. These capacities sum to nine, so nothing
can overlap and no guard can miss the residual domain. The 7 and 13
guards choose distinct rows, and the three named leaf guards are
permuted on the remaining row. Each choice gives unique original
guard phases: at a designated n, reduce modulo the corresponding
doubling order. Restoring 2 possible parities and 2 possible
mod-four phases gives 2·2·3·2·3!=144 addresses.

Translations modulo 36 act freely because the 37-guard has full
period 36. In the normalized chart the remaining translations act
as m↦m+c mod 9. Fix the row of 7 to be row 0; then use a
translation by a multiple of 3 to put the 19 leaf at one fixed site
in its row. The row of 13 has two choices and the order of the last
two leaves has two choices. This gives four translation classes.
The sign of the order of the three row roles (7,13,leftover) and the
sign of the order of the leaf roles (19,37,73), on their cyclic
three-place rings, both flip under a reflection and both stay
under a translation. Their product is invariant. Reflection changes
the row-13 choice after normalization, so there are exactly two
dihedral classes. In m-coordinates, every affine unit acts with
slope equal to its reduction modulo 3 on both three-place rings;
the product remains invariant under the larger affine action.

At exponent n, the guard selector is a non-autonomous digit tree:
read n mod 2, then the other binary digit only on one parity, then
m mod 3 on one mod-4 branch, then the next ternary digit on one of
its three rows. For uniform n the expected number of digit reads
is 1+1/2+1/4+1/12=11/6. This is guard selection with the cover
already given, not the eight adaptive binary probes needed to
recover an unknown valid cover or the carrier size for an
autonomous Rule 90 clock.

## CRT replay and a Fermat boundary

For each of the 144 forced phase vectors (undo the normalizing
translation by adding 0,1,2,3 to every phase), compute
k=sum_p (-2^(-a_p) mod p)·(M/p)·((M/p)^(-1) mod p) modulo M=70,050,435.
Keep the least positive odd representative modulo 2M. The first
two are 78,557 and 2,191,531, and 78,557 has phase vector
(0,1,1,11,15,27,3). This is minimal only in this palette. In this
finite palette the produced numbers exceed every guard prime,
so divisibility proves compositeness, not just a possible equality.

A finite fixed-prime palette cannot serve the same role for Fermat
numbers F_n=2^(2^n)+1: a prime divisor has ord_p(2)=2^(n+1) and
therefore divides at most one member of the sequence. The geometric
two-orientation test has a separate exact scale cost. For n≥1 write
F_n=A²+1 with A=2^(2^(n−1)); any alternative primitive
representation F_n=u²+v² with u≥v>1 satisfies u≤A−1 and v²≥2A.
Thus a fixed height window on the smaller Euclidean parameter could
never detect all alternative Pythagorean orientations. Neither bound
rules out a sixth Fermat prime.
