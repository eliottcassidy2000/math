# Erdős #25: the least small-label upper envelope

2026-12-10. **Status: proved** finite envelope and restricted density criterion. The unrestricted [Erdős #25](https://conjectures.io/problems/erdos25-erdos-25) remains open.

For a finite union A of classes a_i mod m_i, choose a positive integer E and an integer c. Let t=c/E (reduce it to a/b) and put

    d_i = gcd(m_i, E a_i−c),     V = union of the classes a_i mod d_i.

Then V is the **smallest** union of congruence classes containing A whose reduced labels after the affine change z=b n−a all divide E. Minimality is among all such unions, not just enlargements of the given classes one at a time. The rule representation of A does not matter. This gives a canonical enlargement when the [exact CRT budget](erdos25_affine_crt_height_erdos_20261210.md) does not fit.

## 1. Exact projection with one monotone side

Move to z-coordinates. Each input rule becomes A_i'=b a_i−a mod M_i'=b m_i. It is contained in A_i' modulo D_i'=gcd(M_i',E A_i')=b d_i, whose reduced label divides E. In particular the rounded rules still lie in the marked affine phase z≡−a mod b.

To see minimality, work prime by prime on the profinite integers. For p|E let e=v_p(E)>0. Keep the exact valuation of z_p and, for a nonzero component, keep its normalized unit z_p/p^v modulo p^e. For p∤E keep only the valuation, allowing it to increase. Include valuation ∞ for zero components. Every congruence with reduced label dividing E is unchanged under the retained equivalences at p|E and remains true when valuations outside E increase: a nonzero local residue at p|E has at most e unit digits, and at p∤E it must be zero modulo the local prime power. Thus every permissible union is closed under these operations.

Now fix any point y of the rounded class of an input. At prime p, write k=v_p(M_i') and s=v_p(A_i'). The rounded depth is min(k,s+v_p(E)). If s≥k, the original condition is already the same at that prime. If s<k and p|E, the rounded condition preserves the exact valuation s and min(k−s,v_p(E)) unit digits. We can choose an original unit with the required k−s digits and the same retained unit phase as y (fill any further digits from y when k−s<e). If s<k and p∤E, the rounded condition gives v_p(y)≥s, and a local representative of the original residue has valuation s. Choose those original components independently across primes. This constructs a point of the input class whose allowed closure contains y. Hence every permissible union containing A contains the displayed V. The argument proves minimality even among arbitrary sets closed under the stated operations.

For the same center t and two budgets E,F divisible by its denominator, successive roundings equal rounding with gcd(E,F): in z-coordinates their output depth is min(k,s+v_p(E),s+v_p(F)). Thus enlarging a budget in divisibility order shrinks its envelope, and idempotence and the composition law hold exactly.

## 2. Charge only the new union, not the sum of inflated rules

At cutoff X let A=A_X be the undelayed union of active rules. For a sequence of log-dense cutoffs (log X_(j+1)/log X_j→1), suppose one can pick E,c with

    log(2+|c|/E)=o(log X),    log E=o(sqrt(log log X)),
    ν(V_X)−ν(A_X)→0.

Then the delayed union has the expected logarithmic density. Indeed on n≤X every delayed hit belongs to V_X. The upper-bound proof of the [affine cutoff theorem](erdos25_affine_reduced_labels_erdos_20261210.md) is uniform for moving *finite undelayed unions* with those reduced-label, height and phase hypotheses, so it bounds the harmonic mass of V_X by ν(V_X)+o(1). Every fixed finite original subsystem provides the matching lower bound, and log-dense interpolation gives the full limit. The same reasoning uses E≤(log X)^δ if the transformed rounded gcd support satisfies the spectator hypothesis from that theorem. No control of high labels in A_X is needed directly.

For a single input the carrier mass is 1/d_i, so the possible inflation can be enormous. It is the **union excess** that matters. For example at E=1,c=0, if the board already contains multiples of 2, adding any number of rules 2 mod 2q for odd q increases neither the rounded nor the original union; each such rule individually rounds from mass 1/(2q) all the way to 1/2. More generally the exact excess registers only the part of a rounded carrier not already covered. At the opposite extreme an input a mod m with gcd(a,m)=1 rounds to all integers at E=1,c=0, so no uniform vanishing-gap claim is possible. This criterion is not a proof that a small-excess budget and low-height origin exist in general.

The operation separates retained coordinates from independently expandable ones. The [cyclotomic predecessor deletion law](https://github.com/eliottcassidy2000/math/commit/e04b214963bde8b1a2afc34634f3adc00509b6aa) and the signed tensor-grid discussion motivated treating the projection one prime slot at a time, rather than adding independent per-rule penalties. The [historical tournament complement/tiling separation](https://github.com/eliottcassidy2000/math/commit/54f9ed0597b40be88a8393452c94eeee89c3fa9c) is another analogy, not a proof dependency.
