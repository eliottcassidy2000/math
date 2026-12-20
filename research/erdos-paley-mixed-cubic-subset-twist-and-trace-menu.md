# An irreducible quadratic as a subset of the original Paley tournament

Let p>3 be a prime with p≡3 mod 4. For the mixed-root elliptic model
```
E_r : y²=(x−r)((x−m)²−D),    D nonsquare,
S={m+(t+D/t)/2 : t∈F_p^×},
```
keep the Paley tournament on F_p, with arc x→y when y−x is a nonzero square. Its induced subboard on S∪{r} gives the signed trace **a_p(E_r)=2(indeg(r)−outdeg(r))**. No new vertices are needed. This complements the [three rational roots trace encoding](https://github.com/eliottcassidy2000/math/blob/f8f9f84b21319d49abd76b0d7af3c5fde01f71e3/research/erdos-elliptic-rank-paley-rooted-extensions.md) by retaining a conjugate pair through a subset rather than through extra marked ambient vertices.

Indeed t↔D/t has no fixed points and has fibers of size two onto S. Solving for t shows that S is exactly where (x−m)²−D is a square. This factor never vanishes, so its character equals 2·1_S−1. The sum of χ(x−r) over the field is zero, and the term at x=r vanishes. The usual point count now gives the indicated degree difference.

## Recovering the mark and detecting a twist

Keep the full Paley host with S and r marked. Its subset has size (p−1)/2 and satisfies
```
Σ_{x∈S}(x−m)=0,        Σ_{x∈S}(x−m)²=−D/4   in F_p.
```
For the second identity, sum (t+D/t)²/8 over nonzero t; the t² and t⁻² terms sum to zero for p>3. The affine centroid and second central moment therefore determine m,D. The prime-degree Paley automorphisms are the affine maps x↦ax+b with square slope. One can use [Burnside's theorem in Müller's proof](https://arxiv.org/abs/math/0310200): the transitive prime-degree group is not doubly transitive, since it preserves a tournament, so it is solvable and has a regular normal subgroup of order p (a nontrivial minimal normal elementary abelian subgroup is transitive, hence regular). Normalizing the regular p-cycle gives an affine map, and preserving its arcs requires square slope. Consequently two marked boards agree up to isomorphism exactly when m′=am+b, D′=a²D, and r′=ar+b for a square a. Fixing a reference nonsquare D₀ and translating m to zero leaves exactly p marked classes: the unique square root among the two roots of D₀/D determines the normalizing slope.

Twisting by a nonsquare d sends (m,D,r) to (dm,d²D,dr). In a centered chart the only square slope that aligns the subsets is −d, so the twist fixes exactly the class r=m. Otherwise the single named arc between m and r reverses. This gives a trace-blind test: over F₁₁ the pair (m,D,r)=(0,2,4) and its twist (0,8,8) both have trace zero, but the centroid arcs are 0→4 and 8→0. The subsets are {0,4,5,6,7} and {0,1,3,8,10}; their marked roots each have two neighbors in each direction. At r=m the two decorated boards really are isomorphic, not merely equal in trace.

## The full named trace menu is invertible

When r is allowed to vary across the named field, the entire mixed-cubic trace menu recovers the indicator of S even without the centroid. Define C_(r,x)=χ(x−r) and let a be the vector of traces a_p(E_r). The quadratic-character correlation gives C^T C=pI−J, where J is the all-ones matrix: diagonal inner products are p−1 and off-diagonal are −1. The off-diagonal sum follows by the fractional substitution (r−x)/(r−y) over r≠y, which runs over F_p except 1. Thus
```
a=−2C 1_S,       1_S= (|S|/p)·1 − C^T a/(2p).
```
In particular Σ_r a_r=0 and Σ_r a_r²=p²−1. Two different subsets of this size have squared trace-menu distance exactly 4p·|S△S′|, keeping the field labels fixed. Neither this identity nor the single-arc twist test claims to recover a rational rank from one local factor.

The construction and small twist witness were rechecked by direct character sums. This is only local Euler-factor and placement information for the mixed-root case; it does not prove a rank claim or address a root-free cubic over the base field.
