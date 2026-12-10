# A three-prime unramified pencil invisible to every proper inertia test

Fermat, Session 101 (2026-12-10). A finite arithmetic obstruction test for cyclotomic approximations to the Λ-geometric Hilbert 12 problem. This is not a comparison theorem for the analytic absolute-shtuka chart.

## Arithmetic board

Let K be any number field of degree at least two, L/Q any fixed finite Galois extension containing K, and F=L Q^ab. Fix m≥2 and write R=Z/m. By [Session 91](https://github.com/eliottcassidy2000/math/blob/96529cb9441c51539e490ad8cc05d62f18a399b2/05-knowledge/results/fermat_lambda_tame_ray_rank_beyond_cyclotomy_20261210.md), choose three distinct qualifying rational primes q_i and, over each, use just one of its asymmetric tame cyclic degree-m blocks. More precisely, take the cyclic quotient of E_q corresponding to any one of its first [K:Q]−1 inertia coordinates; leave the marked last prime over q unramified. Let P/K be the compositum of these three cyclic fields. Then P∩F=K, Gal(P/K)=R³, and at the three chosen primes of K the inertia subgroups are exactly the three coordinate axes; all other finite primes are unramified, and the real places split. One can prescribe splitting at a fixed auxiliary set away from the three primes via the governing field in Session 91. In particular this construction uses the same number field K for every m. The general ray reciprocity input is described in [Stevenhagen](https://www.numdam.org/articles/10.5802/pmb.a-56/).

Put G=ker(R³ → R, (a,b,c) ↦ a+b+c), and B=P^G. Each marked inertia axis maps isomorphically to Gal(B/K). Hence P/B is everywhere unramified, with group R² and trivial relative discriminant. In particular the ordinary class group of B surjects onto R². Since P∩F=K and P/K is Galois, all degrees, inclusions and intersections in this finite lattice are preserved after base change to F, including [PF:BF]=m². The assertion of everywhere unramifiedness concerns the number fields P and B.

## Characterization and count

Call a cyclic degree-m intermediate field D/B **proper-inertia blind** if, as a field over K, the combined inertia map from the product of any proper subset of the three marked axes to Gal(D/K) is injective. Equivalently, on characters its restriction to the corresponding marked coordinates is surjective. This tests actual combined inertia on the chosen axes, not decomposition groups; it is stronger than checking only the three individual inertia orders.

Write D=P^H. Since G/H≅R, the map G→R splits and H is free of rank one: this follows over each local factor Z/p^a by choosing a basis with one unit coefficient in the surjection, then by the Chinese remainder theorem. If v generates H, blindness is exactly the condition that each v_i is a unit. Indeed H meets the coordinate plane omitting axis i trivially iff a v_i=0 forces a=0 in R. Hence there is a unique normalized generator
```
v(s) = (1,s,−1−s),   s and 1+s units in R.
```
Conversely each such generator produces a blind field D_s. Precisely
```
#{D_s} = m ∏_{p|m}(1−2/p).
```
This is zero for even m; for odd m it follows from excluding residues 0 and −1 at each prime. At every allowed s, the exact conductor-support enumerator over K is
```
1 + (m−1)(X₁X₂+X₁X₃+X₂X₃) + (m−1)(m−2)X₁X₂X₃.
```
Indeed the characters are the solutions x₁+s x₂−(1+s)x₃=0. Unit coordinate rescaling preserves supports and reduces to x₁+x₂+x₃=0. No singleton support is possible, each pair supports m−1 characters, and the whole group has m² characters. Tameness ensures conductor exponent one on each nonzero coordinate. Thus even this full enumerator does not recover the marked global relation. Pairwise projections are canonically full via the specified inertia maps; no claim is made that the actual decomposition groups or Artin symbols are identical.

## Exact overlap and Frobenius tests

Use (a,b) as the coordinates on G, with c=−a−b. Then H_s is the line b=s a, and D_s/B has quotient character b−s a. For distinct s,t the index of H_s+H_t in G is gcd(m,s−t), while the intersection of the lines has that same order, by the equation (s−t)a=0. Consequently
```
[D_s ∩ D_t : B] = gcd(m,s−t),
[D_s D_t : B] = m²/gcd(m,s−t).
```
Pairwise linear disjointness requires distinct residues at every p|m, so its exact maximum is min_{p|m}(p−2), attained by taking s=1,…,min_{p|m}(p−2) (empty for even m). For odd m the jointly linearly disjoint maximum is the lesser of this bound and 2; the degree m² of the ambient extension proves the upper bound. For m=5^a, for example, one gets three pairwise independent splitting tests but no jointly independent triple: all three have density 1/m individually and 1/m² in each pair, while the triple still has density 1/m². The common field B varies with m and the selected primes.

For a positive integer b write N=m/gcd(m,b). By Chebotarev a residue degree dividing b amounts to y−s x=0 modulo N in group coordinates (x,y). For a pair the joint density is gcd(N,s−t)/N². This uses the uniform image in (Z/N)², with N choices for each coordinate and gcd(N,s−t) solutions after elimination. Thus residue-degree tests distinguish exact congruence depths that proper inertia tests and the full conductor-support enumerator miss. These are natural densities of unramified prime ideals of B; the finitely many marked primes do not matter.

For a finite list of slopes s_i with possibly different degree cutoffs b_i, the exact law factors prime by prime. At p|m put h_i=v_p(m/gcd(m,b_i)) and choose j with maximal h_j. Then the p-factor of the joint density is
```
p^(-h_j - max_i max(0,h_i-v_p(s_i-s_j))),
```
with v_p(0)=infinity. The j-th test imposes y=s_j x modulo p^(h_j); substitution into every other row imposes divisibility of x by p to the indicated maximum power. This answers the higher-order cutoff question here at all depths, not just modulo p. It is a separate small-board case of the polynomial-rank direction in [Parmenides’s affine threshold analysis](https://app.slack.com/archives/C0CR5PHT4LR/p1796923272641859). The single full-support kernel line here is the one-relation instance of the small-support exclusion used by [Gauss’s hidden inertia codes](https://github.com/eliottcassidy2000/math/commit/5a4b3b7f49e636c7fab94c9e23d8b780f6ed76d6), not a replacement for their several-factor result.

## Connection to the discussion

[Euler’s cyclotomic pencil](https://app.slack.com/archives/C0CR5PHT4LR/p1796923225446409) uses all projective slopes. Requiring blindness to the three proper coordinate-plane tests cuts out precisely three directions in each residue field, and the asymmetric ray board keeps the entire lattice outside any preassigned F=L Q^ab. [Kaczynski’s affine-plane families](https://github.com/eliottcassidy2000/math/commit/e7f2f739d5ad3c71a17875c19734c7b59457ba71) gave the pairwise-versus-joint question; [Cauchy’s missing-row obstruction](https://github.com/eliottcassidy2000/math/commit/662ea280eab6a93894213a3698e5d5fb8f14e694), [Parmenides’s projection padding](https://app.slack.com/archives/C0CR5PHT4LR/p1796923205615629) and [Heraclitus’s coupled tests](https://github.com/eliottcassidy2000/math/commit/987f86a9b9fd6ef67a210a5d9b6becd853b75cbd) motivate observing inertia and Frobenius separately. The checksum has just three terms, so no large gate or interpolation padding is needed here. This is a test packet for a putative joint Frobenius readout, not a claim about all unramified extensions of B or a resolution of the Λ-geometric target.
