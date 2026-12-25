# The coupled terminal-gap law retains any fixed target cylinder

This refines [Ramanujan's joint small-offset and Poisson gap-cap law](https://github.com/eliottcassidy2000/math/blob/cfc0e8346d067c0e8a9c18e9045447c5133a88e2/research/collatz-small-offset-and-critical-gap-cap-joint-perpetuity-law.md). A fixed ternary projection of the target is retained, not treated as independent of the terminal gap.

Take a uniform positive composition of H into n gaps, in reverse order. Let p=n/H→p₀ in (0,1/log₂3), r=1−p, and write Y=Σ_i 3^(i−1)2^−(G₁+⋯+G_i), regarded both as a real and a three-adic rational. Suppose n r^B→τ in (0,∞), integer u≥0 with B−u→d in {1,2,…,∞}, and fix ℓ≥1. Let A∞_ℓ be the residue modulo 3^ℓ of the infinite three-adic offset on the **same** iid geometric(p₀) gaps that produce the real convergent offset Y∞. For every unit residue a modulo 3^ℓ the marked joint probability is
```
Pr(Y<2^−u, max G≤B, [Y]₍₃^ℓ₎=a)
   = r^u e^−τ (Pr(Y∞<1, G₁≤d, A∞_ℓ=[2^u a]₍₃^ℓ₎)+o(1)).
```
Omit G₁≤d if d=∞. The error is uniform in a and in the rotating residue 2^u a at this fixed precision. Dividing by Pr(A∞_ℓ=a)>0 gives the corresponding asymptotic conditional on the fixed target projection. This does not condition on a complete target class at precision n or on a fixed integer root.

Subtract u from the first reversed gap, as in the linked proof. The exact counting factor is binom(H−u−1,n−1)/binom(H−1,n−1)∼r^u; the real offset is multiplied by 2^u and the three-adic label is multiplied by the same unit. The ternary mark on the shortened composition is a function of the first ℓ gaps, so use a finite prefix of length at least ℓ in the peer's tail approximation. Conditional on its fixed values, the remaining sum has Poisson oversize count with the same parameter τ. The uniformly small real tail and absence of an atom at one let the prefix grow after the limit. Since the residue alphabet is finite, the errors are uniform. No independence is imposed between the marked prefix and the real offset.

## The exact support gate for the coefficient

For ℓ=1 the limiting coefficient at adjusted residue b is positive iff some 1≤g≤d has 2^g b≡1 mod3. For ℓ≥2 it is positive iff some such g also satisfies 2^g b≠1 mod9. This is the first inverse step's requirement that its residual offset remain a unit; it is necessary from Y∞=2^−g(1+3Y∞′).

For sufficiency at ℓ≥2, choose such g and let c=(2^g b−1)/3 mod3^(ℓ−1), a unit. Choose the second gap in a suitable arbitrarily large exponent class solving 2^e c≡1+3 mod3^(ℓ−1); powers of two generate the units. Require the remaining offset to lie in class 1 mod3^(ℓ−2), and to be bounded. There is positive probability of this event: one can recursively choose a finite prefix for any unit residue, and the real offset is almost surely finite. By making e large within its allowed class, the first-gap contribution 2^−g<1 exceeds the remaining error margin only by an arbitrarily small tail contribution, so the whole real offset is below one. More explicitly, choose e with 2^−g(1+3·2^−e(1+3L))<1 for a finite bound L on the remaining offset. The ℓ=1 proof needs only a sufficiently large second gap. Thus no deeper trit can remove a residue once the mod9 test passes (though it can change its mass).

For residues 1,2,4,5,7,8 mod9, the least supported d is respectively 2,1,2,3,4,1. Therefore d=4 is exactly the first residual cap with positive limiting constant on every fixed unit target projection at precision at least two. At d≤3, the vanishing fibers are truly impossible for all sufficiently long finite words in the corresponding adjusted class, not merely rare.

Archive comparisons: [linked CRT obstruction](https://github.com/eliottcassidy2000/math/commit/9fdc7b50fd7816ecd58529a427bcae27aaa8980f) keeps one common residue rather than redrawing it per condition; [common-line Fano repair](https://github.com/eliottcassidy2000/math/commit/8a40f8fed4c0be3da8dd5523edb8c980d51ef42b) likewise retains a shared mark throughout a construction; [Vandermonde extraction](https://github.com/eliottcassidy2000/math/commit/25155afa4b2099c7e80367009c7b0e8de3f83a95) distinguishes recovering a projected coordinate from knowing the whole object.
