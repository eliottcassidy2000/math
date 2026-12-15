# Every fixed raw-gap modulus can hide a penultimate-rail subtraction

The [three-rail test](https://github.com/eliottcassidy2000/math/blob/89fe995b3b4acdfd7e367f444f37f2de4468a05a/research/gilbreath_three_rail_exact_prequadratic_screen.md) concerns a cone on an already pinned wall. The [diagonal test](https://github.com/eliottcassidy2000/math/blob/e42d03a77ba81edc083039be5d9142006ad8612b/research/gilbreath_first_penultimate_rail_charge_and_mod8_screen_20261215.md) uses *folded* half-gaps. The following shows why the entire raw half-gap residue list cannot replace those folded reads in general.

**Claim.** For each fixed integer modulus M≥2 there are two strictly increasing 2-then-odd integer tapes with a pinned wall of ones in the three-rail prequadratic band. They have the same first-column color, the same exact right-parent height, and the same raw half-gap vector modulo M. One uses a positive penultimate subtraction and the other does not. The raw vectors differ only in their last two slots, each by 2M. This is not a claim about consecutive primes. In particular it does not contradict the [three exact raw reads](https://github.com/eliottcassidy2000/math/blob/8e96855669d42ba682e03c0b2d6a17c81a572694/research/gilbreath_three_half_gap_rail_inverse_20261215.md), which retain actual heights rather than residues.

## Construct two packets with a common right parent

Use normalized half-gap units. Let column K=k+1 contain the final pair and prescribe only the penultimate zero (the other three flags are zero). With all plus, the parent half-defects are 1 and k. On the penultimate-ending rail, the half-defect v starts at 1. At column j the choices are v or 2^(j−1)−v. At column j the available values are exactly all odd integers from 1 to 2^(j−1)−1: the previous interval and its reflected copy are consecutive odd blocks. Therefore choose a finite sequence of penultimate reflections that increases v from 1 to 1+2M. Write Δ_j for the successive positive increases (zero elsewhere) and S=Σ_j j Δ_j. All Δ_j are even and Σ_j Δ_j=2M. Each charge reaches A with coefficient one and B with coefficient K−j, so with only these moves the final half-defects are
```
A₁=1+2M,      B₁=k+2MK−S.
```
Here A₁,B₁ denote defects, not heights. All other inverse choices of the first tape are plus.

For the second tape use no positive penultimate or left-edge moves. At one column t+2 on the outside right, take a minus and otherwise take plus. The normalized right operand before that choice is 2^t−t, since its only prior defect comes from the neighboring penultimate hole. The other operand is 2^t−1, so this minus is legal for t≥1. Its charge to the B half-defect is 2(2^t−t). Thus
```
A₂=1,         B₂=k+2(2^t−t).
```
Pick t with 2^t−t ≡ −S/2 mod 2M, and set K=(2^t−t+S/2)/M. Then K is even and B₁=B₂. There are arbitrarily large such t, by the lemma below. Since K grows exponentially in t, choose t so both schedules finish before K and r=B₁=B₂ is below binom(k,2), with k≥11. Both A defects are at most r.

Every raw half-gap before the A slot depends only on inverse nodes whose rightmost first-column leaf lies strictly before the penultimate zero. Thus none of those earlier gaps changes. The A slot differs by −2M from the second tape to the first. Fill the terminal next cell with the sum of the two parents; its value differs by the same −2M because the B heights agree. All half-gaps in the raw row are positive. The first gap is 1 and the prescribed first-column leaves are 0 or 1 in normalized units, so the finite wall is pinned. This constructs the claimed residue collision.

## Elementary congruence lemma

For every n≥1 and every residue y mod n, there are arbitrarily large integers t with 2^t−t≡y mod n. Induct on n. For n=1 it is automatic. Write n=2^a m with m odd, and let L be the order of 2 modulo m (L=1 at m=1). Put d=gcd(n,L)<n. Take sufficiently large t₀ with 2^t₀−t₀≡y mod d by induction. CRT now gives arbitrarily large t≡t₀ mod L and t≡2^t₀−y mod n: the two targets agree modulo d. For t,t₀≥a, their powers of two agree modulo 2^a, and their exponents agree modulo L, hence the powers agree modulo m as well. This proves the claim.

## Small exact check

For M=2, choose penultimate moves at columns 3 and 4 (S=14), t=7, K=64 and k=63. The two B half-defects are both 305. The A half-defects are 5 and 1. The second tape uses just the right-minus at column 9. This example lies well within the prequadratic band and can be checked by the four inverse additions/subtractions above. A shorter witness for raw modulus four, which also uses a left-edge move, is in the [13-half-gap example](https://github.com/eliottcassidy2000/math/blob/4371653d47abe329645b987c5ab8ecbc06b07305/research/gilbreath_raw_prime_residue_cannot_detect_penultimate_rail.md).

This limitation is on raw residues as universal sign information in a pinned model. A prime-specific inequality, exact half-gaps, the actual folded diagonal, or a fixed width/height bound could still distinguish the possibilities.
