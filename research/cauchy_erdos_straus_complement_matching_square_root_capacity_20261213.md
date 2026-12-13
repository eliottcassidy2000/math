# Erdős–Straus: exact square-root correction for the folded antipodal graph

This is the closed-form Type II part of the [folded divisor-residue graph](https://github.com/eliottcassidy2000/math/commit/1e37d606f917fd65bce7c6035cf4b60c972fe522). Let p be an odd prime and x>p/4 an integer. Put d=4x−p>1, assume gcd(x,d)=1, and write G=(Z/dZ)^×. The branch with other denominators pY,pZ works precisely when the divisor cloud of x contains antipodal residues u,−u, by the [factorization and exact inverse](https://github.com/eliottcassidy2000/math/commit/f56c55c112bd4166b98c12e35cbd596785b6da11), which apply verbatim for odd composite d under the gcd condition.

**Theorem.** Write R_d(a)=#{u∈G:u²=a mod d}. Every antipode-free subset of G invariant under τ(u)=x/u has size at most
`(φ(d)−R_d(−x))/2`,
and there exists such a subset attaining equality. In particular if the divisor cloud exceeds this capacity, the fixed first denominator works. The capacity is exact for abstract τ-invariant subsets, not an assertion that any extremizing subset can come from the divisors of an integer.

**Proof.** Pair each vertex with its antipode. The involution τ acts on this matching. When it interchanges two edges, one endpoint on the first and its τ-image on the second are allowed, and two endpoints is best. When it fixes a single edge setwise, either it fixes its two endpoints individually, allowing one, or it swaps them, allowing neither. The swap occurs exactly when u²=−x, and each locked edge contains exactly two such roots. Sum the contributions. The divisor cloud is τ-invariant since integer d'|x implies x/d'|x. The same argument works inside any region that is a union of matching edges and is fixed by τ, with its own root count instead of R_d.

If the odd d has s distinct prime factors, then R_d(−x) is either zero or 2^s: each unit root modulo a prime has a unique lift to that prime power, and CRT combines them. Thus when every local quadratic check succeeds, divisor complementation lowers the ordinary half-group capacity by exactly 2^(s−1). For prime ℓ≡3 mod 4, the condition is exactly that x be nonsquare, lowering capacity by one.

Example: p=41 and x=14 give d=15. Here −x≡1 has four unit roots, so capacity drops from four to two. The cloud {1,2,7,14} meets ordinary capacity without exceeding it, but exceeds the folded capacity. Use the antipodal pair {1,14}: D=196, D'=1, Y=14, Z=1, yielding `4/41=1/14+1/574+1/41`.

This is an exact finite strengthening of the occupancy test, not a method for finding x for every p, and it does not address the additional Type I edges.
