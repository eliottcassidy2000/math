# Exact Burnside correction for overlap fibers: only g=2 mod4 (pass 139)

Directory 000078: operational technology excluded, independent extension of the [shared-fiber equality census](https://github.com/eliottcassidy2000/math/blob/main/research/hadamard-common-fiber-helly-equality-weighted-hypertree-census-20261223.md). Let F_g be its labeled support count in one gP block for k>=3 reduced coprime orders, P=product d_i. We now count the actual cyclic rotation orbits.

The action is free EXCEPT if g≡2 mod4 and every reduced d_i odd. In that exceptional parity class some supports have stabilizer exactly C2, with total number F_(g/2), while the rest are free. In all cases

    O_g = F_g/(gP)                         (ordinary parity),
    O_g = [F_g+F_(g/2)]/(gP)                (g=2 mod4, all d_i odd).

Moreover in the exceptional case the number of short orbits is 2F_(g/2)/(gP), and all short orbits have half the usual length.

Proof. Every sharp support has one positive majority line in each reduced direction; any stabilizing cyclic shift preserves them all. Its projected displacement is in the intersection of independent coordinate axes, hence zero. So stabilizer is contained in the common subgroup C_g. A shift of order c|g acts freely in c-cycles in each fiber, and invariant support requires c divide every L_i=floor(gd_i/2)+1 (each whole selected line is invariant). If g odd, at least one reduced order odd, and gcd(g,(g d_i+1)/2)=1. If g=2v even, L_i=v d_i+1 and gcd(v,L_i)=1. Thus any c divides2. For even reduced d_i L_i odd; for v even again odd; so order2 possible exactly when v odd and all d_i odd. Conversely in that case divide the 2-cycles globally to collapse the common fiber from g to g/2=v. Every fully occupied junction cell remains full; the quota L_i/2=(v d_i+1)/2 is exactly the first-failure quota at v. Hence invariant supports correspond bijectively to the previous equality supports with fiber v. These all exist (star), all have stabilizer exactly2 upstairs. Burnside gives the formula, preserving actual invariant supports, not merely average weight.

Examples reduced3,5,7: g1:1680 orbits; g2:690480 orbits, including 1680 shortened orbits; g3:276138720 orbits; g4:505028536320 orbits. g2 numerator is 144824400+176400; the common-cell fold is exactly the missing orbit correction.

For full tape with backgrounds and color alphabet a, the unique exceptional block must be fixed by any stabilizing rotation, and full-length baseline choices are therefore unchanged. In the nonfree g≡2 mod4 case all nonzero marks monochromatic, so the order2 invariant support bijection also preserves color. Multiply labeled support counts by the exceptional-block/baseline/color factors before Burnside. In other parity cases every colored word is free because its support is free.

## Atlas roots
- [Bott nonfree gluing](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/bott-free-pairwise-helly-and-first-nonfree-hole.md): additive phase cancellation can retain order-two torsion.
- [Antiperiodic digit pairings](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/antiperiodic-digit-pairing-and-merged-wheel-holes.md): folded board requires named pair reads.
- [Cyclic two-break boundary chords](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/cyclic-two-breaks-interval-boundary-chords.md): graph-boundary marks instead of aggregate checksum.

This produces a literal 2-mod4 symmetry cutoff for arbitrary shared fibers. Gauss's integral rank gap likewise distinguishes true common marked transport from each local power. The A000568 Burnside parallel is structural (one actual stabilizer class survives), not an equality of the enumeration sequences.
