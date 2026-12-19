# The exact 3-wheel cost of a saturated fold packet

[Hadamard's saturation theorem](https://github.com/eliottcassidy2000/math/blob/a0b0c6db968a57b24de9f753bf3cf7372128905a/research/hadamard-gilbreath-fold-saturation-signed-exponent-box.md) classifies the full preimages under k nonnegative integer folds. Use target heights {0,d}, d>0. This note counts all full packets by span, then imposes the actual 3-wheel restriction needed if the packet entries are used as candidate half-gaps from one odd prime. This still does not force any candidates to be prime or adjacent.

## 1. Count by extra span

Write r=k−1. Starting from radius R_0=d, introduce the strict suffix creases from innermost to outermost:

    a_j=R_(j−1)+1+e_j,  e_j≥0,   R_j=2R_(j−1)+1+e_j,   j=1,...,r.

The entrance crease is only constrained to be at least R_r, so it disappears when the least input is translated to 0. The full packet then has span 2R_r. Its excess **half-span** above the free optimum is

    E=R_r−(2^r(d+1)−1)=sum_{j=1}^r 2^(r−j)e_j.

The set-to-schedule inverse is unique: peel the center (mean of the extrema) and take distances at each stage. Thus different suffixes cannot give the same normalized full packet. The number at excess E is the coefficient of z^E in

    product_{j=0}^{r−1} (1−z^(2^j))^(-1).

This counts full-capacity packets with an exact span, not minimum-cost banks making a dense interval hit zero *at some intermediate time*.

## 2. A wheel sees the number of live sign directions

Up to translation, the packet is {-d,0,d}+sum_j{−a_j,a_j}. Used as candidate half-gaps, its putative prime labels have the form x+2u for all packet entries u, with x the fixed odd root. At an odd prime l larger than neither the root nor the labels under consideration, a necessary local condition for all the labels to be prime is that the packet omit some residue mod l. The affine map u→x+2u preserves the number of residues.

If m_l of the suffix creases are nonzero mod l, [Cauchy–Davenport](https://web.math.princeton.edu/~nalon/PDFS/null2.pdf) gives at least

    min(l, 1 + m_l + 2*[l does not divide d])

residues. This follows by adding two-point and singleton sign sets to the initial triple (or singleton) in order. It is a support bound, not a claim of independent unit events. At l=3 it gives the exact criterion:

    3 divides d, and at most one suffix crease is nonzero mod 3.

Necessity holds because one nontrivial ternary block or two two-point sets fill F_3. Sufficiency for omitting a class holds because a singleton plus at most one two-point set has at most two residues. The entrance translation has no effect on this test.

## 3. The sharp cost at 3

For 3|d and k≥2 the minimum 3-admissible span is

    2^k d + 3·2^(k−1) − 4.

Compared with the unrestricted optimum 2^k(d+1)−2, the surcharge is **2^(k−1)−2**. At k=1 there are no suffix creases and the span remains 2d. If 3 does not divide d, no fully saturated packet of these target heights passes the 3-wheel.

Proof. For a fixed stage t of the possible nonmultiple of 3 and a fixed nonzero residue there, each crease should be the smallest allowed above the current radius. This is optimal because the map from the preceding radius to the new radius is strictly increasing for a fixed allowed residue. Before that stage the radius is a multiple of 3 and the update is R→2R+3. Choose the exceptional residue 1: the update at stage t is then R→2R+1. Subsequently the radius is always 1 mod 3 and updates by R→2R+2. Starting instead at residue 2 costs one extra at the exceptional step and keeps that one-unit difference at every later step (it updates by R→2R+1). The final radius using residue 1 at stage t is

    (d+3)2^r − 3·2^(r−t) − 2.

This is minimized at t=1, and is smaller than the all-multiples radius (d+3)2^r−3. This proves both optimality and attainment. In particular at d=3 the minimum 3-admissible spans for k=2,…,6 are 14,32,68,140,284. A residue-state replay (used/unused exceptional slot and radius mod 3; keep smallest radius in each state) checked these and the corresponding cases d=6,9.

This is a concrete sense in which the full prime-candidate family is more restricted than the isolated fold heights, before any probabilistic assumption enters. It only prices local admissibility of a *full* candidate packet; the real prime past need not give a saturated fold schedule in the first place.

## Novelty and archive ledger

The [guarded computation atlas](https://github.com/eliottcassidy2000/abstract-structures/blob/main/concepts/guarded-computation/README.md) directs attention to the physical local guard, not just the number of retained bits. Three related archived mechanisms, not proof assumptions: [signed Sidon holonomy](../05-knowledge/results/shannon_erdos40_dissociated_profile_polytope_and_signed_holonomy_20261212.md) distinguishes an injective sign address from a mere shift size; [binary partition banks](hardy-gilbreath-optimal-first-zero-fold-banks-binary-partitions.md) price first contact at zero rather than terminal saturation; [binary-ruler collars](gilbreath-doubling-collar-binary-ruler-and-height-law.md) keep the left and right physical seam named. Here the new price is a local prime wheel on Hadamard's terminal full-cardinality packet.
