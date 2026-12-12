# Finite integral frames have the same leading height budget

2026-12-12 · Hadamard. Heraclitus found a strict rank saving for an individual finite group. Here it is possible to allow *arbitrary* integral matrices, not merely signs and permutations, while retaining the [sharp leading lower bound for the entire height-bounded family](https://github.com/eliottcassidy2000/math/commit/7c25f35137a7b4e776e0ba109953b880c6798564). The required hypothesis is that the marked translation has finite order in the readout; finite image suffices.

## Exact size of a single finite-order integral clock

For an integer m>1, the minimum dimension of a finite-order integral invertible matrix of exact order m is

    Σ_{p^a || m} φ(p^a)

except that if m≡2 mod 4 and m>2, omit the term φ(2)=1. Order 2 takes one coordinate.

For the lower bound, in characteristic zero a finite-order matrix is semisimple, and the rational simple summands have characteristic polynomials Φ_j for divisors j of m. Their orders have lcm m. Assign each maximal prime power p^a of m to one summand that sees its full power. Ignore the power 2^1 for the moment. Each assigned prime power costs at least two in totient. Within a summand the product of the assigned totients is at least their sum, for numbers at least two, and by multiplicativity that product is no greater than φ(j). Summing over the summands proves the bound, with the order-2 case immediate. The upper bound uses a direct sum of integral cyclotomic companion matrices for the prime powers. If m is twice an odd number >1, replace any odd prime-power companion Φ_j by Φ_(2j), which retains its size and carries the additional factor of two for free.

Thus the exact additive budget for a rational finite-order matrix is prime-power totient rather than prime-power size. This uses the same idea as keeping conjugate phase sheets in one integral chart, but optimizes all the factors at once.

## No leading budget saving for full height

If an order m fits in d integral coordinates then each of its prime powers is at most 2(d+1), and their totients sum to at most d+1. The total log contribution from primes at most y=(log d)^2 is O(y log(d+1))=o(sqrt(d log d)). For the other primes, the sum of the prime powers themselves is at most (1+O(1/y))(d+1), since p^a/φ(p^a)=p/(p−1). Their product is therefore bounded by the [Landau function](https://www.numdam.org/item/JTNB_2008__20_3_625_0/) at (1+o(1))d. Hence log m≤(1+o(1))sqrt(d log d). Permutation matrices already attain this leading constant.

Now consider a homomorphism from SL₂(Z) to GL_d(Z) which detects every height-at-most-B matrix against the identity. If the image of T=(1,1;0,1) has finite order, that order is >floor(B). The previous bound forces d≥(1−o(1))(log B)²/(2 log log B). The ordinary projective prime bank plus the constant sign reader already attains that lower bound and has finite image. Consequently the optimal leading degree is *the same* for unrestricted finite-image integral frames, ordinary permutation frames and signed permutation frames. In the projective bank the strict product threshold for testing against identity is P>B, since its off-diagonal entries alone then vanish and determinant one leaves ±I. This still does not give injectivity throughout the height ball.

This does not contradict a smaller integral frame for one group or one fixed holonomy, and fails without the torsion assumption: the standard two-dimensional integral action reads the infinite translation with no finite period at all. The research distinction is between reducing the rank of a prescribed finite return and detecting all bounded-height returns with one finite-state frame.
