# A three-port Mondrian height grid has an exact divisor window

The [equal-area three-port star](https://github.com/eliottcassidy2000/math/blob/5043b9187e13ce9c873e398560a2c3ae81f67a72/research/mondrian-multi-terminal-seam-stars-exact-algebraic-degree.md) puts ports at 0,a,N, with an interior seam of height b between 0 and a. Here a and b may be selected as positive integers, given the binary top height N. This **height-only search** admits an exact divisor characterization.

## The window

There is a bijection between positive integer placements (a,b) and divisors d of N² satisfying

    N/3 < d < N,
    d ≡ N (mod 2),
    N²/d + 2N − 3d ≡ 0 (mod 4).

The inverse formulas are b=(N−d)/2 and a=(N²/d+2N−3d)/4. For odd N both congruences are automatic: d is odd and N²/d≡d (mod 4). For even N with e=v₂(N), the two congruences reduce to v₂(d)=1 for e=1 and 2≤v₂(d)≤2e−2 for e≥2.

Proof: clear denominators in 1/b+1/(b−a)+1/(b−N)=0. This gives a(N−2b)=b(2N−3b). In any valid placement, the reciprocal identity puts b below a/2<N/2; then a<N in the displayed equation is equivalent to b<N/3. Conversely 0<b<N/3 forces a>b and a<N for the displayed rational value of a. Substitute d=N−2b and rearrange to 4ad=N²+2Nd−3d². Positivity and the two integrality tests now give exactly the divisor window. For the even-power rule, when e=1, d must be even and a numerator divisible by 4 forces v₂(d)=1. When e≥2, d with valuation 1 makes that numerator 2 mod 4, while valuation at least 2 works exactly when N²/d is divisible by 4.

This rules out every odd prime-power grid, since the largest proper divisor of N² below N is at most N/3. For a dyadic grid the only divisor in the window is d=N/2; it works exactly when 8 divides N, at (a,b)=(5N/8,N/4). For example the first odd semiprime grid N=15 has (a,b)=(7,3). Cross-checked the divisor formulation against direct integer search over b for every N≤400.

## Searching for the port can expose a factor

Suppose N=pq for distinct odd primes p<q. The only possible divisor in the strict window is d=p², and it works iff q<3p; all other divisors below N are at most q≤N/3. Thus on the promise of a **balanced odd semiprime** q<3p, the placement is unique. Recover its small factor by `gcd(N,N−2b)`. With the factorization available the placement follows immediately from the displayed formulas. This gives a functional equivalence on this promised family, not a hardness result for arbitrary Mondrian tilings and not a decision reduction: on the YES promise there is no decision bit to recover. Checking a specified (a,b) remains elementary and polynomial; the issue here is recovering the unknown marked port.

The [two-terminal divisor split](https://github.com/eliottcassidy2000/math/blob/4f2bd209876cd0ea7de45e6af26901a48576d09a/research/mondrian-integer-port-divisor-law-and-primitive-rectangle.md) counts width/height scalings of a fixed prototype; the divisor here changes an internal height and the relative positions of three ports. [The abstract one-axis test](https://github.com/eliottcassidy2000/math/blob/b4d2f27c17a925ce10a05dec0afc70fa36b0b097/research/mondrian-one-abstract-axis-graph-polynomial-layout-test.md) recovers a layout when the two exterior ports and graph are retained. [Named residue guards](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/named-rail-lists-and-common-residue-guards.md) explain why freeing one additional boundary coordinate changes the search. This calculation does not impose integral rectangle widths or construct a perfect Mondrian tiling or a SAT reduction.
