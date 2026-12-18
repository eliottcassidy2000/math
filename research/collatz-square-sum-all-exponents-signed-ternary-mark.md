# Every square-sum exit exponent, with a signed rail and a ternary mark

Let s=±1 and y=(3x+s)/2^e be the next odd iterate of a positive odd x, with e=v₂(3x+s). Require that x+y=t². This treats the directed square-sum edges proposed in the [485 cube](https://github.com/eliottcassidy2000/math/blob/2398e5667d38eb7610a89113423e2b7c8242c5e3/research/collatz-485-square-sum-edge-return-91.md) and [220-halving live cube](https://github.com/eliottcassidy2000/math/blob/0527392f8c8b6fad1777c54e7de813c955ee41d7/research/littlewood-collatz-220-halving-live-cube-square-sum-exit.md) uniformly.

## Exact signed classification

Put D=2^e+3. Then

    x=(2^e t²−s)/D,    y=(3t²+s)/D.

For each e≥1, the graph has such an edge if and only if 2^e t²≡s mod D for some even t. The congruence guarantees both values integral; t even makes them odd, certifying the exact valuation. Any valid root class supplies infinitely many positive edges, since D is odd. In fact:
- Plus rail: precisely the even exponents. For even e the right-hand side after dividing by 2^e is a unit square at every prime power of D. For odd e≥3, D≡3 mod 8 and the Jacobi symbol (2/D)=−1, so the required class is nonsquare. At e=1, D=5 and the same symbol is −1.
- Minus rail: precisely the odd exponents for which every prime divisor of D is 1 or 3 mod 8. For even e≥2, D≡3 mod 4, so some prime divisor is 3 mod 4 and the target is minus a unit square. For odd e the required class is −2 times a square: it is a square exactly at the stated prime factors, all roots lifting by odd-prime Hensel. In particular e≡1 mod 4 is impossible on this rail, since 5|D. The entire minus condition is prime-factor-wise, not a Jacobi sign: e=11 gives D=7·293; both factors fail but the Jacobi sign alone passes.

Thus no odd starting value has square-sum exits on *both* rails: one rail always has exactly one halving, and e=1 never works on either. This is a structural difference between an accidental common square adjacency and a simultaneously traversable exit. The first exponents are attained by plus 9→7 (sum 16, e=2) and minus 3→1 (sum 4, e=3).

## Keep the incoming mark, without fixing a single exit depth

Suppose the joined x must be in a specified ternary class a mod 3^J, J≥1. By the Chinese remainder theorem, the only extra condition is

    t² ≡ a + (3a+s)·2^(−e) mod 3^J,

independently of the condition at D and t even. For the required parity of e (even on plus, odd on minus), as e runs over its 3^(J−1) classes mod 2·3^(J−1), the right side runs once through all lifts of a+1 mod 3. This follows from the order of 2 modulo 3^J and the fact that 3a+s is a unit. Thus:
- a=0 mod 3: every exponent of the correct parity passes the ternary test, since each lift of 1 is a square.
- a=1 mod 3: no exponent passes it.
- a=2 mod 3: exactly 1+Σ_{j=1}^{floor((J−1)/2)} 3^(J−2j−1) classes pass. These are zero and the classes of even positive valuation 2j with unit square part.

On the plus rail these are the full exponent densities and each class has infinitely many actual edges. On the minus rail apply the independent prime-factor condition as well; no density for that additional arithmetic sieve is asserted. For a=2 the conditional fraction among exponents of the right parity tends to 1/8. This expresses the price of a ternary register as a loss in the *set of outgoing exponents*, complementary to the [common backward word](https://github.com/eliottcassidy2000/math/blob/bd9b9fb96fa57c457e785c0269d78fe109d36597/research/collatz-join-cubes-shared-backward-word-exact-budget.md) price in total halvings.

For the 220-halving live cube, a=971 and J=6: *exactly 31 of 243 even exponent classes work* (and each works at all positive representatives). All are 4 mod 6. The possible exponents modulo 486 are
    4,22,28,40,58,76,94,112,130,148,166,184,190,202,220,238,
    256,274,292,310,328,346,352,364,382,400,406,418,436,454,472.
One implementation: form the square set of residues t² mod 729 and iterate the inverse-doubling recurrence for 486 steps, testing the displayed ternary expression at even steps. The arithmetic conditions guarantee actual positive exits and allow the cube's local requirements for sufficiently large x; they neither close a cycle nor prove general descent.

## Archive connections that do arithmetic work

- [Odd-square Pythagorean coordinates](https://github.com/eliottcassidy2000/math/blob/main/05-knowledge/results/odd_square_20260921_triangles.md): turning a square-sum equality into a root parameter produces the two rational label formulas, instead of searching a pair of integer labels.
- [Zsigmondy wheels](https://github.com/eliottcassidy2000/math/commit/b5e79967755c60fcd7fdd3ed0183a6e5e475a8b8): the good exponent set is a full residue wheel at the marked prime 3, but the single aggregate character at the varying denominator fails; retain each prime factor for the minus rail.
- [Collatz intercept and clock](https://github.com/eliottcassidy2000/math/commit/cf47d8595837f9cac21c6f95ce05f09ea11e3d80): the dyadic exponent read and integral ternary lift are distinct. Here modulo 3^J one fixed-parity doubling orbit hits the entire allowed first-digit class exactly once.
