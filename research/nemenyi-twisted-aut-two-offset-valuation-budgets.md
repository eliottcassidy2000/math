# Twisted ordinary Aut updates have two offset valuation budgets

Assume the partial-semilinear scalar marker theorem and update of [Hadamard](https://github.com/eliottcassidy2000/math/commit/967d9a7) in its established scope. Let Q=p^f−1, L=Q/n, s|f, and β mod L satisfy L | β Q/(p^s−1). The update has h=gcd(L,p^s−1), L'=L/h, s'=ord_{h/gcd(h,β)}(p), and (p^s−1)β'=β(p^s'−1) mod L, with β' read modulo L'. Order modulo 1 is 1.

For each prime ℓ|Q put l=vℓ(L), b=min(l,vℓ(β)), δ=l−b, a=vℓ(p^s−1). Then

* l'=(l−a)_+.
* r=max(0,min(l,a)−b)=max(0,δ−l').
* s'=lcm over ℓ of ord_{ℓ^r}(p).
* δ'=(δ−vℓ(p^s'−1))_+.

Proof: the first three identities are gcd and order identities. Write a'=vℓ(p^s'−1) ≤a. If l>a, divide the update congruence by ℓ^a; its unique solution modulo ℓ^(l−a) has clipped valuation min(l−a,b+a'−a), where a negative exponent is excluded by solvability (and if β vanishes mod ℓ^l the RHS vanishes). Subtract from l−a. If l≤a, solvability requires b+a'≥l, hence δ≤a' and both sides vanish. This also handles a=0.

Consequently at rung j, l_j=(l_0−Σ_{i=0}^{j−1}vℓ(p^{s_i}−1))_+, while δ_j=(δ_0−Σ_{i=1}^j vℓ(p^{s_i}−1))_+. The difference is exactly one shifted time index; neither unit twist values nor modular inverse choices enter the order schedule. This does NOT identify isomorphism types from valuations. Norm closure imposes δ≤vℓ(Q/(p^s−1)), and the multiplicity of a clipped deficit δ is φ(ℓ^δ), including one at zero; CRT multiplies these counts. Thus the order trajectories admit a finite weighted valuation census.

An independent direct modular replay checked 19,629 updates (p=3,5,7; f=2..10; sampled up to forty divisors L, every s|f, up to five norm-closed twist residues). Zero mismatches. The pure valuation rule was compared against direct congruence division and inversion rather than against itself.

This is a pure finite-group arithmetic refinement of the [odd field price](https://github.com/eliottcassidy2000/math/commit/ee04da7aa9a897a807b6d24c68649fda6a29b9a0), not a solution to finite-group halting. Related structures: half-jet insertion (offset depth), Catalan two-budget CRT margin, and the Gilbreath first-hit distinction (old versus new tariff).
