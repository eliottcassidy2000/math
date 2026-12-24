# Raw power-sum edges: the height census and the exact sixth-power guard

A literal accelerated Collatz transition x→y with guard j=v₂(3x+1) has x+y=m^e (fixed e≥2) exactly by the formulas
```
A_j=2^j+3,
m even,  2^j m^e ≡ 1 mod A_j,
x=(2^j m^e−1)/A_j,    y=(3m^e+1)/A_j.
```
Take m positive; the congruence makes both x and y integral since A_j is coprime to 3, and both are positive odd. In particular every admissible guard supplies an infinite progression of roots. This generalizes the [square-edge height census](https://github.com/eliottcassidy2000/math/commit/85e9e2579586b514ff9ce6c155334e3a4ec877e8), not the [along-orbit sparsity theorem](https://github.com/eliottcassidy2000/each-problem/commit/39c749318d58c913f489620702cdac9942f663a2).

## Sixth power: exactly the positive multiples of six

For squares, even j is necessary by the original Jacobi-symbol argument. For cubes **and even j**, one must also have 3|j. This latter statement is not just the mod-7 test: that test rules out j≡2 mod3, whereas cubic reciprocity handles the other nonzero class too.

Let j=2r, b=2^r, and use the Eisenstein ring Z[ω], ω²+ω+1=0. The norm of γ=b+sqrt(−3)=b+1+2ω is A_j=b²+3. It is coprime to 2 and 3. If 3∤j and 2^j m³≡1 mod A_j, then at every prime ideal dividing γ the cubic character of 2 is trivial: the character of 2^j is trivial and j is coprime to 3. The product Jacobi symbol (2/γ)₃ would therefore be 1.

Use the primary associate γ₀≡−1 mod 3. If b≡1 mod 3 then γ≡ω² mod 3 and γ₀=−ωγ. If b≡−1 mod 3 then γ≡−ω mod 3 and γ₀=ω²γ. In either case γ≡1 mod 2, so γ₀ mod 2 is ω or ω². Since 2 is inert, Z[ω]/(2)=F₄ and neither is a cubic unit there. By [cubic reciprocity for primary Eisenstein integers](https://www.math.columbia.edu/~gyujinoh/ANT_revised.pdf#page=133), (2/γ)₃=(2/γ₀)₃=(γ₀/2)₃≠1. Reciprocity extends from primary primes by multiplicativity; sign units have no effect. This contradicts the assumed cube root. Conversely if 3|j then 2^(−j/3) is a literal root modulo A_j.

A sixth-power raw sum is both a square and a cube, so j must be divisible by 6. If 6|j the root 2^(−j/6) modulo A_j proves sufficiency, with infinitely many even lifts. For example j=6, m=34 gives a literal sixth-power edge. For cubics with j≡2 mod3, regardless of parity, 7|A_j and 2^(−j)≡2 mod 7 is not a cube, so these guards are all forbidden. Cubic guards with odd j≡1 mod3 are not classified by this argument; j=1 gives the literal edge 3→5 with sum 8. The exact sixth-power result does not claim a classification for higher multiples of six (it supplies a necessary condition there).

## Fixed e count and joint height law

Let R_{e,j} count roots of the congruence modulo A_j. For p^a||A_j with unit group order φ, put g=gcd(e,φ). The local factor is g if 2^(jφ/g)≡1 mod p^a and zero otherwise; multiply by CRT. Thus R_{e,j}≤e^ω(A_j)≪_{e,η}A_j^η, and it is positive whenever e|j. Each root gives one even progression of period 2A_j, counted up to m≤((A_j X+1)/2^j)^(1/e). As j is determined by the start and 2^j≤3X+1, summing the one-per-root rounding errors and extending the convergent main sum gives
```
E_e(X) = C_e X^(1/e) + O_{e,ε}(X^ε),      every ε>0,
C_e = sum over j≥1 of C_{e,j},
C_{e,j}=R_{e,j}/(2 A_j^(1−1/e) 2^(j/e)).
```
To justify the error, take η smaller than ε; the tail of the main sum is O_{e,η}(X^(1/e−1+η)). Also the contribution of the +1 in the root cutoff is bounded via the mean value theorem and the convergent main sum.

Conditional on a uniformly selected marked start ≤X, x/X and the guard are independent in the limiting distribution: x/X has CDF t^(1/e) on [0,1] and guard j has mass C_{e,j}/C_e. The destination y/X is therefore jointly supported on the rays y/X=(3/2^j)(x/X) in the limit. In particular, the limiting fraction also satisfying y≤sX is the weighted sum of min(1,s2^j/3)^(1/e). These statements follow first on finitely many guards by the progression count and then by the same convergent tail bound. They do not equate height sampling with sampling one trajectory.

## Archive and source reads

[S293's excursion factor](https://github.com/eliottcassidy2000/math/blob/1b10419581589c2b2b4ab81a743302a7d2143979/05-knowledge/results/session293_cycle_returns_20261113/control/MODULE_IDEAL.md#L15-L39) contrasts exact named local multiplicity with free choices. [S297's prime-pair wheel](https://github.com/eliottcassidy2000/math/blob/1b10419581589c2b2b4ab81a743302a7d2143979/05-knowledge/results/session297_parity_cutoff_20261113/BRIDGES.md#L15-L39) separates a modular bijection from a physical one; here the root progression *does* lift to a physical edge. [S298's nondyadic H47 source](https://github.com/eliottcassidy2000/math/blob/1b10419581589c2b2b4ab81a743302a7d2143979/05-knowledge/results/session298_exact_target_geometry_20261113/TWO_WIDTH.md#L15-L39) retains a phase condition rather than just supplying aggregate outgoing counts. [Weil's prime-power collector](https://github.com/eliottcassidy2000/each-problem/commit/4686491f03eca9a72407f45c949c06570fd1c547) also keeps exact local power fibres, but the present primary unit appears through cubic reciprocity and the odd Collatz edge has to lift literally.

Plasma resumed [polynomial samples L1486–1552](https://github.com/plasma-ai/collatz/blob/356812b5f350b4c518d42897b2b8d17495ff7754/paper/parts/p02_two_starts/polynomial_samples.tex#L1486-L1552), where coalescence yields a finite joint-frequency rank formula on completed labels. Random passage [sparse values L990–1045](https://github.com/plasma-ai/collatz/blob/356812b5f350b4c518d42897b2b8d17495ff7754/paper/parts/p05_non_reaching_orbits/sparse_values.tex#L990-L1045) sets the separation and entropy budget for the distinct-image theorem. Neither is used to prove the raw-edge census or the reciprocity obstruction.
