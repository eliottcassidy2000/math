# Exact gap collisions for the 1/2 batch sizes

The [Ferrers carry spectrum](https://github.com/eliottcassidy2000/math/blob/8dc68a238d612a2e29c5b2f90f1c0dbd197c566b/research/euler-gilbreath-ferrers-consecutive-loss-gap-spectrum.md) with batch sizes 1 and 2 has X=4 and Y=2. Write the carry type as (u,v)=(j−1,b). Two distinct types have equal gaps **if and only if** their exponent pairs (2u,v) are reversals of each other. In particular an odd v never collides. For a finite r-by-ℓ carry rectangle, set M=min(r,ceil(ℓ/2)). Exactly binom(M,2) gap values have two distinct carry types; every other gap value has just one type. The multiplicities of actual successor gaps are obtained by adding the two original carry multiplicities when applicable.

Proof. If g is half the gap, the geometric-sum identity gives

    3g+1 = 2^(2u+v+1) + 2^(2u) + 2^v.

Put a=2u and b=v. If a≠b, the binary expansion has three distinct set bits: the largest is a+b+1 and the smaller two give the unordered pair {a,b}. If a=b>0, the expansion has two distinct set bits at 2a+1 and a+1, determining a. If a=b=0, the right side is 4, giving just one set bit. These cases cannot collide across cases. In the three-bit case the second orientation is admissible exactly when both exponents are even and both belong to {0,2,...,2(M−1)}. Counting unordered distinct pairs proves the finite census.

For example, the types (0,2) and (1,0) share gap 8. This equality is not an ambiguity in decoding the schedule from its exact loss: it is an ambiguity in decoding which successor carry occurred from the size of the gap alone. The two powers of two furnish an exact distinction between a state read and an increment read, as suggested by the [geometric limit law](https://github.com/eliottcassidy2000/math/blob/854a30a3a596cf331ab06f1b54adf661ff4d7cc8/research/gilbreath-ferrers-gap-geometric-limit-and-tail.md). This is the synthetic scheduling model only.
