# Exact square-chord gate on a long odd-run cooling rail

[Shannon’s mod-17 veto](https://github.com/eliottcassidy2000/math/blob/77e3ca0f1d2b1674d3bda0fa6530acdb99cd203f/research/collatz-mod17-cooling-square-chord-exact-phase-veto.md) tests a prime at which the forward coefficient vanishes. Taking all prime powers of that coefficient gives a necessary **and sufficient** test for the square chord on the exact forward cylinder, before using any reverse word. It does not imply that a square rival occurs.

Use the positive shortcut rule. Let k,r≥1 and n=2^k m−1, m>0. Require exactly k initial odd steps followed by exactly r halvings; the odd landing is y=(3^k m−1)/2^r. Put A=2^(k+r)+3^k and B=2^r+1. The square chord n+y=z² exists exactly when

    z² ≡ −2^(−r) B (mod A).

Indeed m=(2^r z²+B)/A, and z must be even since n,y are odd. Conversely A is odd and any residue solution has infinitely many positive even lifts. Such a lift makes m odd and
     
    3^k m−1 = 2^r [3^k(z²+1)−2^k]/A,
     
where the bracket is odd. Thus the parity certificate holds exactly, not just modulo 2^r. When 3^k>2^(k+r), the landing is above n on every lift (and all earlier coolings are above it). This is a pre-drop square chord, not a descent proof.

For p^v exactly dividing A let w=v_p(B). The exact local count of z classes mod p^v is
     
    p^floor(v/2)     if w≥v;
    2p^(w/2)         if w<v is even and (−2^(−r) B/p^w | p)=+1;
    0                otherwise.
     
For a nonzero residue, equality forces matching valuations, then the unit square root lifts uniquely at every further level for either unit sign. The nilpotent case is z divisible by p^ceil(v/2). Multiply local counts by CRT to obtain ρ. As m varies up to X the number of square chords is ρ √X/(2√(2^r A))+O_(k,r)(1): positive even roots occupy ρ classes modulo 2A and m is strictly increasing in z. For r even the 2 part of the Legendre symbol is already a square.

Two exact reasons to keep the factors separate:
     
- k=12,r=2 gives A=547825 and B=5. Mod 5 the chord equation has the zero root; mod 25 there is no root since the right hand side has odd valuation 1. This veto is invisible to a field-only check at 5. In fact the same check kills every k≡2 (mod 10) with r=2: 3/2 has order 10 modulo 25 and its square is −4.
- k=10,r=4 gives A=75433=241·313 and B=17. The Jacobi symbol of −17 is +1, yet its Legendre symbol is −1 at both 241 and 313. Two forbidden factors cannot cancel in the square-root bank.
- A live control has k=4,r=2, A=145, z=50, m=69. The actual odd endpoints 1103 and 1397 sum to 2500, with no earlier drop.

A useful modular pre-pass on each landing: first test residue units at the primes dividing A; if the residue is zero, don't accept the field result until comparing valuations of B and A. Further square-rival tests must restrict to the surviving root progressions, not choose a different m. The infinitude and counting statements here are for chords alone.

Archive transfers: [Fermat/Bott integer lift](https://github.com/eliottcassidy2000/math/commit/8ee13e71f68aed5d2cf78c50dd4e42897061bfed); [prime-layer phase gluing](https://github.com/eliottcassidy2000/math/commit/9f052ff5326c397f2ad4acab752b682d805f5923); [Frobenius cluster precision](https://github.com/eliottcassidy2000/math/commit/7b8787b0eae60110eb4879d02ce655249e1165bd). The first suggests keeping the integral lift, the second not aggregating local signs, and the third testing at the first nonzero digit rather than at the special fiber.

## Transfer to every finite parity tape, in its actual dyadic lift

On either signed rail T_s(x)=x/2 for even x and (3x+s)/2 for odd x, fix any nonempty binary tape of length h with o odd steps. Its admissible seeds form one class mod 2^h: inductively extending a tape by one bit chooses one of the two lifts because the inherited numerator has odd leading coefficient. On the class n=n₀+2^h t the actual endpoint is y=y₀+3^o t. Thus the chord is precisely

    n+y=C+A t,  C=n₀+y₀,  A=2^h+3^o (odd).

On a specified refinement t≡t₀ mod 2^d, retain the two conditions on the **same root**:

    z²≡C mod A,   z²≡C+A t₀ mod 2^d.

These are necessary and sufficient by CRT because A is odd; every pair of local root classes gives a positive ray of roots, preserving the entire tape and the coarse or refined seed class. The exact prime-power count above applies with −2^(−r)B replaced by C. The dyadic test is truly independent only at the root level, not at the rival level. If a tape has all forward slopes >1, each produced sufficiently large seed stays above its starting height throughout. For a slope equal to 1 use the actual signed additive numerator instead.

This isolates the forward read in the [depth-64 step-five census](https://github.com/eliottcassidy2000/math/blob/c44d62d6861101b7b82433ade2a8c22fdaba045b/research/collatz-depth64-earliest-chord-five-all-classes-square-rival-exclusion.md). It also separates the square chord of a free forward tape from [Hardy's fresh-meeting mod-3 obstruction](https://github.com/eliottcassidy2000/math/blob/9ea5c65f0c55296eb6569e56ce1a2bdb6ef6efe3/research/collatz-minus-adjacent-square-seed-companion-chord-mod3.md): introducing the already fixed square seed and square companion adds constraints this free-root lemma does not preserve.

## Two signed shores: exact simultaneous count

Following [Euler's signed same-address examples](https://github.com/eliottcassidy2000/math/blob/f701b847f8e7364cc2909ef4a28a4381b311808e/research/collatz-signed-raw-chord-exclusion-same-address.md), pair reflected dyadic cylinders. For a plus seed n≡n₀ mod 2^(h+d), require the minus seed to be ≡−n₀ there. Their chord residues are opposite modulo M=A·2^d in the coordinates of the preceding section: reflection sends the signed affine map and the chord to their negatives, and shifting either seed by 2^(h+d) changes its chord by M. The two nonnegative seeds can be chosen independently in the paired cylinders; they are not asserted to be literal negatives as positive integers.

The number of pairs of root residues mod M is the product of these factors. For odd p^v exactly dividing A and w=v_p(C):
     
- if w≥v, the joint factor is p^(2floor(v/2));
- otherwise it is 4p^w precisely when w is even, p≡1 mod4 and (C/p^w | p)=+1, and zero otherwise.
     
For the 2-part, if C=0 mod 2^d the factor is 2^(2floor(d/2)); if C=2^(d−1) mod 2^d and d is odd it is 2^(d−1); otherwise it is zero. Indeed when v₂(C)<d, strip the common valuation, which must be even; simultaneous unit roots of b and −b are possible only at remaining precision one since odd squares are 1 mod 4. This includes d=0 via the zero case. A modulus on the chord may equivalently be read using another refinement of the seed coordinate, but must not be mistaken for that seed modulus.

Consequently if h and o are both even, A is a sum of squares with relatively prime bases, so every odd prime divisor is 1 mod 4 and the odd-prime two-shore gate is exactly the single-shore gate. The dyadic factor can still split the signs. In the k=4,r=2 example both unrefined signed rails genuinely survive: plus chord endpoints 1103 and 1397 give 50²; minus endpoints 177 and 223 give 20² (m=11). This does not retain the rival square mark.
