# Transverse relative trace leaks at the first digit, and its deep leak has exact elementary divisors

2026-12-12. Extends [Gauss's adjacent one-axis trace](https://github.com/eliottcassidy2000/math/commit/57290dc45acb1cd84f36afb8f77ba5ec750bd898) and [Euler's k-level extension](https://app.slack.com/archives/C0CR5PHT4LR/p1797055668350739). The first-digit result complements [Shannon's deeper transverse product](https://app.slack.com/archives/C0CR5PHT4LR/p1797055646190639): at the same time as products of hidden elements survive on independent axes, the relative trace can make a hidden element visible much earlier than in one dimension.

Let A_j=Z_p[(C_{p^j})^d], B_j its normalization, I_{j,h}=A_j∩p^h B_j. Fix a≥1 and embed A_a→A_{a+k} by x_i=y_i^(p^k). Write E for the normalized relative trace, equivalently the coefficient projection onto the subgroup A_a. Output visibility is measured in B_a/p^hB_a; exact zeros here are the jointly hidden classes.

## At one level of enlargement, two directions force failure already modulo p

Put M=φ(p^a), t_i=y_i−1 and s_i=x_i−1. For d≥2, take

    f=t_1^(pM−1)t_2.

Every source branch evaluates it into p times its ring of integers: its degree pM equals the ramification degree of the highest branch, and each t_i has normalized p-valuation at least 1/(pM) or is zero. But

    E(f) ≡ ± s_1^(M−1) mod p,

which is visible at the target branch x_1=ζ_(p^a). In fact in characteristic p the coefficient projection of (y_i−1)^(pq+r), 0≤r<p, is (-1)^r s_i^q: use (y_i−1)^p=y_i^p−1 and only the constant term of (y_i−1)^r survives projection. The result is nonzero at the target in ramification degree M (also for p=2).

This persists for **every retraction equivariant for the independent relative wild symmetries** sigma_j:y_j↦y_j^(1+p^a), fixing other coordinates. Let b_alpha be the retraction of y^alpha for the coset digits 0≤alpha_j<p. If alpha_j≠0, equivariance gives (x_j^(alpha_j p^(a−1))−1)b_alpha=0. The geometric unit with augmentation alpha_j allows deletion of alpha_j from the exponent. Cancellation of the monic factor x_j^(p^(a−1))−1 shows b_alpha is divisible by Φ_(p^a)(x_j), over the other coefficient rings and modulo p. At every target branch that factor is either zero or p, hence b_alpha is invisible mod p. The only trace coset that contributes to branch values is therefore alpha=0 with b_0=1. Every equivariant retraction has exactly the same branch read as E at this precision, so none preserves the kernel. Multiplying f by p^(h−1) and reducing a possible map mod p proves the same impossibility at **every** precision h≥1. This does not require the same retraction to be chosen at different h.

More generally, already modulo p the image of the source kernel under E contains the target augmentation-ideal power

    (s_1,…,s_d)^max(0, M−floor(d(p−1)/p)).

To see this on each eligible target monomial with exponents q_i, take the input exponents pq_i+p−1. They lie within the source truncations and their total degree is at least pM. In particular if d≥p^a, **every** target class can be obtained from a jointly hidden source class modulo p.

## Full, exact high-precision loss for k levels and d directions

For h≥d(a+k), the group of leaked branch reads is

    (Z/p^(dk))  ⊕  (Z/p^((d−1)k))^(p^(ad)−1).

In fact each nontrivial target branch O_i=Z_p[ζ_(p^i)] has leaked ideal p^(h−(d−1)k) O_i mod p^h, and the trivial branch has leaked ideal p^(h−dk)Z_p mod p^h. These ideals vary independently.

First note that |(C_{p^{a+k}})^d| B_(a+k)⊂A_(a+k): the Fourier inverse of an integral tuple has coefficients in |G|^(-1)Z_p by sums of field traces of integral elements. Thus I_(a+k,h)=p^h B_(a+k) in this precision range, and it suffices to compute E on the normalization.

For a fixed character of the subgroup, E is average over the p^(dk) extensions of that character; this follows by summing over the character group of the quotient. For a nontrivial target character of exact order p^i, **every** extension has order p^(i+k), since taking its p^k-th powers in the coordinate tuple gives the target. The extensions break into packets of p^k conjugates relative to Q_p(ζ_(p^i)). A source factor in one packet contributes its relative field trace divided by p^(dk). For O_(i+k) over O_i, the relative trace ideal is exactly p^k O_i: the monomials 1,ζ,…,ζ^(p^k−1) are an O_i basis, and all except 1 have trace zero because the embeddings send ζ to the p^k multiples ζ μ. At the trivial target character, the trivial source branch alone gives the full p^(−dk) coefficient, and the other trace numerators are integral. Different Galois orbits of target characters have disjoint sets of lifting source orbits, so these ranges are independently attainable. Multiplying back by p^h proves the claim. The sum of residue degrees as Z_p ranks of the nontrivial target factors is p^(ad)−1, giving the Smith form displayed above. Its length is k[1+(d−1)p^(ad)]. This reduces to the k bottom digits of the cited one-axis result and shows exactly where that result changes in rank two.

The bound on h is only used for the high-precision formula. The first-digit witness and symmetry obstruction have no high-precision hypothesis; the full intermediate Smith profile is a separate problem. Neither normalized trace nor wild-equivariant retraction transports all hidden marks on this finite model.
