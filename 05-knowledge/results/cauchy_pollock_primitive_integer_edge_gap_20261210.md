# Primitive local-to-integer failures near Pollock's balanced shell edge

There are explicit, coprime Pollock moment pairs (A,B) with a real solution and an integral solution over **every** Z_p, but no solution in Z^5. In fact one can make whole blocks of missing ordinary tetrahedral targets at a prescribed total; a positive fraction of the block still passes the stronger **same-shell** local test. This is an obstruction to integer sufficiency of the joint local sieve, not a counterexample to [unrestricted Pollock](https://conjectures.io/problems/pollocksconjecture-pollock-tetrahedral).

Let t be a positive multiple of 1386 and require A=10t²+3 to be nonzero mod 13,23,47. These restrictions still give infinitely many t (for instance take multiples of 1386·13·23·47). Define

    M = 20t³+12t+10,
    I_t = [10t³−3t+2, 10t³+9t/2] ∩ Z,
    n = M A + B  (B∈I_t).

Then none of these (15/2)t−1 consecutive excess targets above 5T_(M−1) is represented by five ordinary tetrahedrals with index total 5(M−1). Every target is real feasible at that total, and exactly (5/77)|I_t|+O(1) of them pass all joint local tests at their unique real-compatible A. Among them, the explicit pair with B=At+1 always works locally and is primitive (gcd(A,B)=1). The excess is at the critical shell-separation scale: n/M^(5/3)→10/20^(2/3). Thus these are not just fixed tiny counterexamples inflated by imposing common divisibility.

## Rounding one coordinate changes the exact cubic maximum

For offsets Σz_i=0 write A=Σz_i²/2, B=Σz_i³/6. The [real fixed-A envelope](https://github.com/eliottcassidy2000/math/blob/6b0deef8c6ef567b0522c73a4ddca3cf994c8a61/05-knowledge/results/cauchy_pollock_all_prime_balanced_shell_sieve_20261210.md) is |B|≤w(A)=A^(3/2)/√10. At A=10t² the top is 10t³ and is attained by (4t,−t,−t,−t,−t). Convexity of w gives
    w(10t²+3) ≥ 10t³ + 9t/2,
so the whole proposed block is real feasible on its shell. The sphere bound |z_i|≤√(2A)<M−1 makes the corresponding real indices x_i=M−1+z_i nonnegative.

For integer offsets, however, set x=max z_i>0. The other four sum to −x, so Cauchy gives A≥5x²/8. At A=10t²+3 this excludes x≥4t+1. To turn that one-coordinate rounding into a cubic loss, use the pointwise nonnegative polynomial (x−z_i)(z_i+c)². Summing and using Σz_i=0 gives

    6B ≤ 2A(x−2c)+5xc².

Minimize in c by taking c=2A/(5x), then use that the resulting bound increases with x>0:

    B ≤ F(x)=Ax/3−2A²/(15x),
    F(4t)=10t³+2t−3/(10t).

If x≤4t−1, then F'(x)≥A/3, so
    B ≤ F(4t)−A/3 < 10t³−3t+1
for t≥1 (the difference is bounded away already by (10/3)t²−5t+2>0). If x=4t, write the other four coordinates as −t+y_i. They satisfy Σy_i=0 and Σy_i²=6, so their squared values are necessarily 4,1,1,0, with the two unit entries opposite in sign to the entry of magnitude 2. In those two symmetric cases the cubic moments are exactly 10t³−3t±1. Thus the **integer maximum is exactly 10t³−3t+1**, attained at (4t,−t+2,−t−1,−t−1,−t). The block begins one integer above that maximum. This is a quantization effect at the contact coordinate, not a congruence at an overlooked prime.

## A single shell is forced for the scalar target

For T_x=binom(x+2,3) one has the exact excess n=MA+B whenever Σx_i=5(M−1); here A must be an integer for integer x_i. It suffices to rule out any other integer A' admitting real offsets with x_i≥0. That constraint gives z_i≥1−M, so
    n = Σ z_i²(3M+z_i)/6 ≥ (2/3)MA',
and hence A'≤(3/2)(A+B/M)≤(3/2)A+1. The short interval of possible labels allows a monotone lower envelope: MA'−w(A') is increasing on 0≤A'≤(3/2)A+1, since w'(A')=O(t) while M≫t³ (the stated constants suffice already for t≥1). Also w(A+1)<10t³+7t, by squaring both sides. Thus M>B+w(A+1), and the lower envelope at A+1 is strictly above n. The upper envelope MA'+w(A') increases as well and at A−1 is strictly below n, because M>w(A−1). We have excluded all A'≠A, even allowing real points in those shells.

## The all-prime density inside the forbidden block

Use the [dyadic](https://github.com/eliottcassidy2000/math/commit/d44f7e9ed037da838d850ac1b729bc27da001928), [ternary](https://github.com/eliottcassidy2000/math/commit/cb14c141da46d9e51135bff4fda839282a5ed645) and [remaining odd](https://github.com/eliottcassidy2000/math/commit/b757a5c238203b0c91adb24fc1b1a3b4467ec6bb) joint images.

- At 2, A≡3 mod 4, so the two-odd branch is exact and accepts precisely odd B.
- At 3, A≡3 mod 9, so its only primitive band accepts B≡±1 mod 9; the origin recursion cannot apply because 9∤A.
- At 5, A≡3 and no B is excluded. At 7, A≡3, and precisely B=±2 mod 7 fail. At 11, A≡3 and 3A³≡4, so precisely B=±2 mod 11 fail.
- At 13,23,47, A is a unit by hypothesis; at 19 it is a unit automatically (−3/10 is a nonsquare there). These primes impose no more restriction. Every other prime has full joint image.

CRT gives exactly (1/2)(2/9)(5/7)(9/11)=5/77 of all B, with period 1386. The explicit B=At+1 is 1 at all four filtering moduli and belongs to I_t. No integer witnesses exist even for these all-prime pairs. For example t=1386 satisfies all unit conditions; there is also a smaller primitive example t=18, A=3243, B=58375, verified directly by the same charts (the all-prime **block density** assertion was only for the stated t family).

## Three archive transfers
- [June involution modulus and separate gradings](https://github.com/eliottcassidy2000/math/commit/4fd57483b61f8dad5ba6b081b76f31e63475242a): keep the additive parity and odd-prime masks separate until combining the local count; comparing the two as scalars would miss the exact period.
- [October electrical dual certificates for projected ellipsoids](https://github.com/eliottcassidy2000/math/commit/47db5920a858b0c32e76cc80d19c6607ed75dd71): a real extremal certificate is not a lattice hit. Here an elementary nonnegative polynomial gives a dual certificate for the cubic after rounding its contact coordinate.
- [November invertible-root-change census close-out](https://github.com/eliottcassidy2000/math/commit/77ec1945341992a066a6f2a977ca037fd6459ff7): keep exact residual integer misses distinct from local spectra. The present family certifies misses for all its parameters by inequality, not by extending a finite census.

The seminar's marked-clock discussion likewise suggested retaining the largest individual coordinate instead of relying only on the marginal quadratic and cubic signals. No implication for the unrestricted five-tetrahedral question is claimed: another index total could represent the same n+5T_(M−1).

For an independent small-case check, at A=3243 enumerate sorted first three offsets in [-80,80], then solve for the last two from their prescribed sum and sum of squares. There are 556 sorted integer tuples, and their maximum B is 58267, attained at (-19,-19,-18,-16,72), as the formula predicts. The explicit all-prime target B=58375 passes the real envelope but is strictly above this integer maximum.
