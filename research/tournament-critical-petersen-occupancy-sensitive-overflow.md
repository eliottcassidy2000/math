# Occupancy-sensitive unrestricted switch threshold on a Petersen face

On a critical projective face let the occupancies be a≥q and b,c≤q, and keep the old-to-new clone patterns fixed while allowing every new-new arc to vary. Let m=max(b,c). The exact excess above the one-apex baseline is

    q(b+c)(a−q) + 2qbc

whenever a≥max(2q,q+2m). In particular the [uniform 3q cutoff](https://github.com/eliottcassidy2000/math/blob/fcbdecec65fe90f2dad8db1729c0718ca0cd66a9/research/tournament-critical-petersen-overfull-shared-omission-ledger.md) is needed by this argument only at full small-shore occupancy. The prior half-cap result still applies also below 2q.

## The two payments meet at the actual occupancy

Reset AA as in the shared-ledger proof. In one B lane, let x count canonical AB arcs, f flipped BC neighbors, and r unflipped BC neighbors; f+r≤c. For x≥r the [original repeated-site pool](https://github.com/eliottcassidy2000/math/blob/ad95bdbe7c050f99bac5ce60b0902c9c9eb6e971/research/tournament-critical-petersen-overfull-half-cap-full-model.md) pays the exact endpoint penalty r min(a−x,2q). Only x<r matters. It suffices here to pay 2qr. Subtract the same lane baseline q(a+f−q) and that quota from each of the two distinct lower bounds on the same lane pool. The original repeated-site bound and the shared omission ledger give, respectively,

    P ≥ x(a−x−q) + q(q−2c+f),
    L ≥ x(a−2q−x) + q(a−q−2c+f).

Indeed x+f<q in this case, so the original positive part may be expanded, and replacing r by c−f weakens each bound. We compare the two lower bounds, rather than adding them. Put z=2c−q. If c≤q/2 the previously known half-cap *lane* inequality already works, regardless of the other lane. Otherwise z>0. At a=q+2c the ledger term is x(z−x)+qf, nonnegative for x≤z. In the remaining range z≤x<r≤c the original term is x(2c−x)−qz+qf, nonnegative because x(2c−x) is increasing up to c and takes value qz at x=z. Since both estimates are nondecreasing in a, this covers a≥q+2c. Use b instead of c in the opposite lane.

The pools can be compared independently for each endpoint: both estimates are on the old-site and repeated-A pools of the shared-ledger proof, and those pools are disjoint between lanes. The surviving unflipped BC pairs are priced by the remaining all-new transversals and their old BC-completing sites. Thus the ordinary 2q charge per BC pair holds, and the [canonical-large-arcs construction flipping all small-shore cross arcs](https://github.com/eliottcassidy2000/math/blob/d0ac6255d53e92029b71868233faae35c6b41afa/research/tournament-critical-petersen-overfull-face-sparse-shores.md) attains it.

This leaves a gap between the half-cap rectangle and the occupancy-sensitive cutoff, not a claim that any smaller occupancies yield a counterexample.
