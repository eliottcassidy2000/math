# Uniform starting point for the four-tap split prime sign

The [four-tap split sign](kaczynski_grh_four_tap_polylog_split_prime_cutoff_20261211.md) uses P=(D_4−2)^2(4−D_4), A=d^4 and d=ceil(C log(q+3)). Its forward implication under GRH has an **absolute starting point X₀**, not one depending on q. The conjectural arithmetic sign is not proved.

For a primitive Dirichlet character ψ of conductor f≤q, including ζ at f=1, write
 S_ψ(Y)=Σ_{n≤Y}Λ(n)ψ(n)(1−n/Y).
Assume GRH for the primitive conductors dividing q. Mellin inversion from c>1 to Re s=1/4 gives
 S_ψ(Y)=1_{ψ principal}Y/2−Σ_ρ Y^ρ/[ρ(ρ+1)]+O(Y^(1/4) log(q+3)).
All constants are absolute. On Re s=1/4, L'/L≪log((f+3)(|t|+3)): compare log derivatives at 2+it by subtracting the zero expansions; zeros with |γ−t|≤1 are distance ≥1/4, and the rest contribute an inverse-square tail, using the [uniform Dirichlet zero count](https://arxiv.org/abs/2005.02989). The gamma terms are bounded by the same logarithm. The kernel is integrable there, no zero is crossed other than nontrivial zeros and no trivial zero or kernel pole is crossed. Horizontal contours may pass at distance ≫1/log((q+3)(|t|+3)) from zero ordinates and vanish by the two kernel powers. The same proof with Mellin kernel 2/[s(s+2)] gives the analogous statement for weight (1−(n/Y)²), principal main term 2Y/3.

Average induced characters modulo q. For each, the correction from omitted primes dividing q is ≤Σ_{p|q}floor(log Y/log p)log p≪log(q+3)log(2Y); hence this same bound works after averaging. The resulting weighted von Mangoldt row for n≡1 has principal part Y/[2φ(q)], annihilated by P. The critical-line residue series after applying the four-tap filter and normalizing by d³ is ≤√X/8 for C large, by the previous zero-count argument. The vertical remainder is ≪X^(1/4)log(q+3)/d².

To pass from that von Mangoldt row to the prime row, first remove squares. With Z=√Y, their sum is
 (1/φ(q)) Σ_{χ mod q} Σ_{p≤Z} (log p) χ²(p)(1−(p/Z)²).
Replace prime sums here by von Mangoldt sums at cost O(√Z) by Chebyshev's bound (proper powers up to Z). The inherited ψ for χ² has conductor dividing q, and the second Mellin bound just given applies. It shows the square row is a constant depending on q times √Y with remainder
 O(Y^(1/4)log(q+3)+log(q+3)log(2Y)).
Thus P removes the main term, with the same absolute normalized bounds as before. For k≥3, the entire power row is bounded absolutely by Σ_{k≥3} θ(Y^(1/k))≪Y^(1/3): the k=3 term dominates Y^(1/4) log(2Y). After normalization the k≥3 correction is O(d^(−5/3) X^(1/3)). The bad-prime error at all taps is O(d^(−3)log(q+3)log(128d^4 X))=O(log(2X)) uniformly. Therefore
 |T_q(X)| ≤ √X/8 + O(X^(1/4)+X^(1/3)+log(2X))
with one absolute constant for every q. Choose X₀ absolute so the right side is ≤√X/4. The existing margin (1/2)√X is then uniform and strict. Conversely, imposing the sign for X=m³ beyond this absolute starting point still implies each fixed-q eventual sign and hence its fixed-q GRH converse.

This argument controls the conductor-dependent tail without assuming a uniform explicit formula at the prime side. It uses an absolute zero bound, so it does not supply an independent proof of the signed prime inequality.
