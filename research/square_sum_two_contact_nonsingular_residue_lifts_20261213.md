# Two square contacts with modular marks: sufficiency and a first obstruction

Start with [Euler's rational two-contact compiler](https://github.com/eliottcassidy2000/abstract-structures/commit/6bbdf8febb3ee427b36742aed6d9fb932a7cf5f3), the [rank-and-residue forest card](https://github.com/eliottcassidy2000/abstract-structures/commit/76b126c247e868c212c8a31ae69cac38f6397094), and the [quotient-valued seam incidence test](https://github.com/eliottcassidy2000/math/commit/65321cae3b321ac4bdfa17e59432833086f25867). The forest test is edge-by-edge. The conic permits a second contact, but modular data may now contain a real gluing condition.

## Positive theorem for odd modulus

Let G have an insertion order with at most two older neighbors per vertex (equivalently, G is 2-degenerate). Independently prescribe the final numerical rank order, vertex residues r_v modulo an **odd** modulus m, and desired residues s_{uv} of the positive square roots on all edges. Suppose s_uv²≡r_u+r_v (mod m). For each two-contact step and every prime ℓ dividing m, require that at least one of the **two new edge-root marks** be nonzero mod ℓ. Then the complete marked realization exists: distinct positive integer labels in the specified rank order, exact induced square-sum graph G, and all the stated vertex and root residues. No polynomial height bound is claimed.

**Two-contact proof.** Suppose the two older labels are a,b, both rational and integral at the primes dividing m, with their prescribed residues. Let D=b−a≠0, and parameterize the positive square roots by
[
u=(D/t-t)/2,qquad v=(D/t+t)/2,qquad x=u^2-a=v^2-b.
]
Over the reals take t of the sign of D, with 0<|t|<√|D|. Both roots are positive; this branch reaches every positive x, so the required insertion interval gives a nonempty open real interval for t.

At ℓ^k∥m, let u₀,v₀ denote the prescribed root marks. If v₀−u₀ is a unit, impose t≡v₀−u₀ mod ℓ^k. Since D≡v₀²−u₀², the two formulas give u≡u₀,v≡v₀. Otherwise v₀+u₀ is a unit (ℓ odd and at least one mark nonzero). Take t in a sufficiently small ℓ-adic neighborhood of D/(v₀+u₀): then D/t≡v₀+u₀ and t≡v₀−u₀ mod ℓ^k. The center is nonzero and ℓ-integral; finite congruence precision, possibly above k, suffices. Thus x has its prescribed residue and both roots remain integral at ℓ.

At earlier nonneighbors employ exactly the original compiler's prime-divisor argument on its squarefree quartic 4t²(x+c); select a different auxiliary prime for each nonneighbor, avoiding primes dividing m and denominators. Impose odd valuation there so x+c is a nonsquare. These are finitely many independent prime-power congruences on t. CRT with a sufficiently large denominator congruent to 1 modulo their product gives a rational t meeting all of them and the chosen real interval. For a zero- or one-contact step use respectively x=t or x=t²−a; prescribed residues there are direct, and the same nonedge tests use a linear or quadratic polynomial. At the end all labels and edge roots are integral at primes dividing m. Clear their denominators by a common scale K chosen to satisfy K≡1 mod m (the denominators are prime to m); multiply labels by K² and positive roots by K. This preserves ranks, inducedness, and all residue data.

## Why mere edge congruences do not suffice

Already take a triangle, prescribe every vertex odd and every edge root even, modulo 2. The edge tests all pass modulo 2, but no labeling works modulo 4: two odd labels sum to an even square only when one is 1 mod 4 and one is 3 mod 4. The odd cycle cannot alternate. This distinguishes the forest result, where all compatible residues lift, from cyclic carriers. The odd-modulus unit hypothesis above is sufficient, not a necessary condition for every cyclic instance. **Even a bipartite cycle can fail at odd modulus.** On a four-cycle prescribe all vertex residues 0 modulo 9, edge-root residue 3 on one edge and 0 on the other three. All mod-nine edge tests pass. Modulo 27 the first sum must be 9 (because (3+9t)²≡9), and the others must be 0. The alternating sum of the four edge sums must vanish identically, a contradiction.

There is a general **exact first-lift test** for any modulus m. Choose integer representatives r_v,s_e with the mod-m compatibility and put c_e=(s_e²−r_u−r_v)/m. Lifting to mod m² means choosing vertex digits α_v and root digits z_e with
[
\alpha_u+\alpha_v-2s_e z_e\equiv c_e\pmod m .
]
Eliminating z_e imposes exactly the *sum* incidence congruence α_u+α_v≡c_e mod gcd(m,2s_e). Thus each edge has its own quotient and the signs are those of a sum rather than a difference. At m=2 this is a binary incidence system and every cycle sum of c_e must vanish; on the all-odd triangle all three c_e are odd. An exact first-lift test is not automatically a global rational-square construction in singular cases.

A small nonsingular control is the triangle on ordered labels 5,20,44: the three roots are 5,7,8 and all are units modulo 9. The edge-only obstruction above, the nonsingular two-contact lifting theorem, and the [unmarked three-contact obstruction](https://github.com/eliottcassidy2000/abstract-structures/commit/88f0564746c068be5802d40a5d783f6079d2372a) are separate limits. None resolves graceful labeling on consecutive ranks or square-sum Hamiltonicity.
