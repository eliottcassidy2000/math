# Square-sum exits from the sharp two-mark Collatz stencil

The [sharp two-mark joint collar](https://github.com/eliottcassidy2000/math/blob/69157dcb341fc5247b4e4bea7caf8011ff4b6c4a/research/collatz-exact-two-mark-joint-height-collar.md) uses forward halving words (1,3,3) and (2,4,1); the [marked cube square-sum exit](https://github.com/eliottcassidy2000/math/blob/0527392f8c8b6fad1777c54e7de813c955ee41d7/research/littlewood-collatz-220-halving-live-cube-square-sum-exit.md) asks for an actual odd Collatz edge whose endpoints add to a square. Apply that test to these two words. The terminal progressions are reflections: y = 11 mod 54 on the plus rail and y = 43 mod 54 on the minus rail. Despite this reflection, **the minus rail has no square-sum exit at any halving depth**. On the plus rail the exact admissible exponents are **6 and 12 mod 18**. The first exit is **1685 → 79**, with 1685+79=42².

## From a join to an oriented square-sum edge

For sign s = ±1, exponent a>=1 and B=2^a, solve y+z=t²; the edge equation is Bz=3y+s, so

    y=(B t²-s)/(B+3), z=(3t²+s)/(B+3), t positive and even.

Write D=B+3 and y0=11 or 43 as above. There is an exit iff an even t satisfies B t² = s mod D and B t² = D y0+s mod 27. These are independent by coprimality of 27 and D; evenness of t makes both resulting integer labels odd and automatically fixes y mod 54 once its class mod 27 is correct. Positivity and all minimum-site constraints hold on sufficiently large representatives. The two terminal classes follow directly from inverse numerators: the constants for the two start formulas are 31 and 85, so 2^7 y = 31s mod 27 and y is odd.

* **Minus:** y0=1 mod 3. An odd a would force t²=2 mod 3. An even a would require (3t)²=3 mod D, since B=-3 mod D and s=-1. But D=7 mod 12, so the Jacobi symbol (3/D)=-1. Both cases are impossible.
* **Plus:** an odd a would require (3t)²=-3 mod D. Here D=2 mod 3, so (-3/D)=-1. With even a, B is a square and invertible mod D; t congruent to either signed inverse of 2^(a/2) works mod D. The remaining condition is t²=11+7·2^(-a) mod 27. This right side is divisible by 3. The only squares mod 27 divisible by 3 are 0 and 9. For even a, the order of 2 mod 27 is 18, and substitution gives exactly a=12 (square 0) or a=6 (square 9) mod 18. CRT now supplies infinitely many exits at each such exponent.

## Smallest edge and exact extended collar

At a=6, D=67 and the smallest positive even t is 42. To check this by hand, t must be divisible by 3 but not 9, and t=±42 mod 67 (the inverse of 8 is 42). The only smaller positive possibility satisfying the latter is 25, which is odd. At a=12, t must be a multiple of 18; no such t below 42 has 3t²+1≥4099. For subsequent allowed a>=24 the denominator alone excludes t<42. Since y increases in both t and B on this domain, 1685 is the least joining terminal with a square exit, not merely the first at fixed a.

The actual paths are

    7987 → 11981 → 4493 → 1685 → 79
    7985 →  5989 → 1123 → 1685 → 79.

Once the common exit is included, the least *joint* collar on this stencil is 11981/79. Indeed y>=1685, a>=6, z< (2y-1)/3, and the maximum old site is (64y-11)/9. The new ratio B(64y-11)/(9(3y+1)) increases with B and y, simultaneously minimized at the witness. Thus an exact square relation in the square-sum graph does not come free in the height geometry. This is a marked-stencil result, not a claim about all square-sum edges, all two-mark joins, or the Collatz conjecture.
