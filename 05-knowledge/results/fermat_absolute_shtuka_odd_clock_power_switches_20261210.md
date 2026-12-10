# Fermat 16: independent power switches in odd-primary arithmetic clocks

**2026-12-10. PROVED for explicitly constructible elementary abelian quotients of Q at every odd coefficient prime ℓ.** Extends [the universal central carrier](fermat_absolute_shtuka_universal_central_artin_carrier_20261210.md) beyond binary coefficients. The channel's difference between a finite residue range and compatible phase control suggested switching arithmetic power coordinates without changing any of the allowable mixed interactions. Background: [Adem on the cohomology and Bocksteins of elementary abelian groups](https://personal.math.ubc.ca/~adem/ConMcohomology1.pdf) and [local reciprocity](https://www.math.columbia.edu/~chaoli/docs/ClassFieldTheory.html#sec:lcft).

## 1. Exact admissible subspace

Take distinct p_i≡1 mod ℓ. Let K_i be the cyclic degree-ℓ subfield of Q(ζ_(p_i)), and K their compositum. Suppose that each p_i splits completely in every K_j with j≠i. The disjoint inertia groups give V=Gal(K/Q)=F_ℓ^r, marked by the K_i. Then the allowable cyclic-central F_ℓ extension classes comprise exactly

    all commutator coordinates  +  independent power coordinates i with p_i≡1 mod ℓ².

In particular dim W=binom(r,2)+a where a counts those conductors. There is a least-degree joint carrier of degree ℓ^(r+binom(r,2)+a) over Q, and it can be chosen unramified outside the original conductor primes. At a nonzero central extension a nonzero power coordinate is an ℓ-th power of a lift equal to a nontrivial central element; for odd ℓ the power map is linear in V.

**Class calculation.** For the quotient characters x_i, degree-two classes have the basis x_i∪x_j (i<j) and βx_i, with β the C_(ℓ²) lifting obstruction. At p_i all x_j except x_i restrict to zero. At every other finite place they are unramified, and unramified cup products vanish because the procyclic unramified Galois group has ℓ-cohomological dimension one. Real places are harmless at odd ℓ. Thus all mixed cups die locally. This implies global vanishing: restrict to F=Q(ζ_ℓ), injectively by corestriction and the prime-to-ℓ index, identify the constant module with μ_ℓ over F, and apply the Brauer local-global injection.

If p_i≡1 mod ℓ², βx_i is zero already by the cyclic ℓ² subfield of Q(ζ_(p_i)). Otherwise its local obstruction at p_i is nonzero. Indeed x_i has nonzero tame inertia there, so any C_(ℓ²) lift must send inertia onto C_(ℓ²) (the unique proper maximal subgroup maps to zero in C_ℓ). Local reciprocity identifies the relevant ℓ-primary abelian inertia with the ℓ-part of F_(p_i)^×, which forbids this. Every other βx_j vanishes at that place since x_j is split. This proves both the basis separation and that no forbidden power coordinate can be recovered by adding mixed terms.

**One carrier, no new primes.** The basis-compositum and annihilator argument of Fermat 15 works over F_ℓ without change. Each global lift can first be made unramified wherever K is unramified: choose an unramified local reference with the same quotient via a lift of Frobenius; the difference is a central local character. Its inertia part corresponds by local reciprocity to a character of Z_p^×, realized by a global Dirichlet character of p-power conductor. Twisting by that character cancels the unwanted inertia at p without changing it at other primes. There are finitely many such corrections. This works at p=ℓ as well, and nonzero classes remain surjective. Thus the computed minimal degree is attained over the fixed rational open.

## 2. Every pattern of power switches occurs

Inductively suppose p_1,…,p_(j−1) chosen. Over F=Q(ζ_ℓ), form the compositum of the old K_i, the Kummer fields F(p_i^(1/ℓ)), and Q(ζ_(ℓ²)). The old K_i F compose to an extension with trivial conjugation action of Δ=Gal(F/Q) on its elementary abelian relative group; it is disjoint from Q(ζ_(ℓ²)) over F by ramification at ℓ (the old abelian extensions are unramified there). The Kummer compositum has relative group on which Δ acts by the nontrivial cyclotomic scalar character, since the p_i themselves are rational. Its intersection with the compositum of the two trivial-action parts is therefore F: the common quotient would have both scalar and trivial action. This is precisely where the odd-prime assumption enters this argument.

We can consequently prescribe a Frobenius acting trivially on F, all old K_i, and the Kummer compositum, and acting on Q(ζ_(ℓ²)) either trivially or by any fixed nonidentity element over F. These restrictions are preserved under conjugation over Q, so Chebotarev supplies a new rational p_j. It splits in the old fields. Splitting in the radical fields makes each old p_i an ℓ-th power modulo p_j, which is exactly splitting of p_i in the new K_j. Thus either congruence switch is possible at every step, without losing any mixed commutator class.

At ℓ=3, r=2, small directly checked conductor pairs are:

| conductors | residues mod 9 | a | degree of joint carrier |
|---|---|---:|---:|
| 79,97 | 7,7 | 0 | 27 |
| 37,103 | 1,4 | 1 | 81 |
| 109,199 | 1,1 | 2 | 243 |

For each row the two cubic-power checks in the opposite residue fields both equal 1, namely p^((q−1)/3) mod q and q^((p−1)/3) mod p. The rows have the same elementary abelian quotient rank and the same full mixed commutator freedom; the isolated power switches cause the factor-of-three degree jumps. The previously recorded 7,181 pair is another a=1 example.

**Scope:** the carrier is finite Galois/Artin descent. The classification tells a proposed F₁–Habiro comparison which odd-primary power data must be independent of its mixed holonomy layer; it does not supply the analytic comparison functor itself.

## Appendix: distinct readout laws for odd commutators and powers

At odd ℓ, a repeated winding alone only reads the linear power map L:V→F_ℓ and cannot recover the alternating commutator form B, because the commutator terms cancel in the ℓ-th power. The chosen-query budget is exactly d if one can request both kinds of scalar readings: use basis powers on the a allowed axes and pairwise commutators on the binom(r,2) basis pairs; fewer than d scalar queries cannot separate ℓ^d classes.

Here is a sharp random analogue of [Parmenides's binary winding prefactor](https://app.slack.com/archives/C0CR5PHT4LR/p1796898548669779). Independently sample uniform pairs (v,w)∈V² and for each read (L(v),B(v,w)) in a fixed central frame. For r≥2 let Q=1/ℓ+(1−1/ℓ)/ℓ². In the space of classes in §1 the probability that k such packets fail to determine the class is

    [r choose 2]_ℓ · Q^k + O_(ℓ,r)(q^k)     for some q<Q.

A nonzero form B of rank 2s vanishes on a random pair with probability 1/ℓ+(1−1/ℓ)ℓ^(−2s), by conditioning on whether v lies in its radical. If L≠0 as well, requiring L(v)=0 strictly decreases that probability (take any v where L≠0 and w=0). If B=0 and L≠0 the failure probability is 1/ℓ. Thus the extremizers are rank-two alternating forms with L=0. Up to nonzero multiples there is exactly one for each codimension-two radical, and the events for different radicals have strictly smaller intersection probability: take v in one radical and not the other, then choose w distinguishing them. Bonferroni on this fixed finite family gives the prefactor. Uniform quotient marks may be implemented in a fixed marked finite quotient by Chebotarev sampling in the limit; no finite-window effective rate is asserted.
