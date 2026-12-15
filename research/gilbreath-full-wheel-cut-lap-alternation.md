# The full-wheel Gilbreath cut can change only across a lap seam

The [255255-wheel cheap pairs](https://github.com/eliottcassidy2000/math/blob/4562e6b20c9e6664e2a894a2b98740725aa7fb39/research/gilbreath-synchronized-cheap-pairs-full-wheel-cut-neutral.md) are cut-neutral. The stronger fact is that **any odd jump is neutral in the alternating read unless it crosses the unique defect edge of the lifted lap**. This prices arbitrary synchronized walks, not just walks assembled out of bounces.

Use the [synchronized signed lift](https://github.com/eliottcassidy2000/abstract-structures/blob/d2b9c6515b6896e9a34323651acaf66a184937f4/abstract-concepts/gilbreath-synchronized-wheel-singleton-parity-second-lap.md): W=255255, z_j≡−p_j/2 mod W, and z_(j+1)−z_j=2t_j−1 for gap 2(1+Ht_j) with H≡−2 mod W. Every visited residue is a unit. Set u≡−z/2 mod W, h=(W−1)/2. The selected cut is M(u)=1_{[u−5141]_W≥h}.

## Exact alternating phase

Let w(z)=2M(−z/2)−1. From the half-turn identity in the source,
```
w(z+1)=−w(z) except on the edge (244974,244975) mod W,
where w(z)=w(z+1)=+1.
```
Indeed the exceptional u at the right endpoint is 5140. In the lift, the defect edges are at (s,s+1), s=244974+jW. The right endpoint is divisible by five and the left by three. Thus they cannot be crossed backwards by a −1 step of a unit walk; positive odd jumps may skip them. The quantity a(z)=(−1)^z w(z) flips exactly across each such edge and stays constant between defects. Along the walk the index of this lap phase is nondecreasing, even though z can make local −1 steps.

Write the N visits as maximal consecutive time intervals of constant lap phase. In each such interval w(z_j) alternates, since each step is odd. Thus only its odd visit count contributes to the signed cut imbalance, by exactly +1 or −1 according to its starting sign. In particular, if the endpoint displacement is D=z_(N−1)−z_0 and J is the exact number of defect edges between them, then
```
 |2·(# selected visits)−N| ≤ J+1 ≤ floor(D/W)+2      (D≥0).
```
If D<0 no defect was crossed and the imbalance is at most one. The first bound uses only the monotone phase; it even ignores lap intervals jumped over by a long step. It also gives a short replay: record the parity and initial sign of each visited lap interval, not counts of all long gaps.

For a closed residue walk of winding L around the z-wheel, record its visits without the repeated endpoint. Then the sharper **absolute imbalance at most L** holds. On the circular word a failure of alternation is precisely a jump crossing an odd number of defect edges. Their number is ≤L; cutting at those failures decomposes the circular word into alternating runs, each of imbalance at most one. If there are no failures the closed word alternates and has imbalance zero. The winding bound is sharp in the modular model: take every jump to be +W from a single unit residue. Every visit has the same sign, the winding equals the number of visits, and the step is legal at quotient cost (W+1)/2. That is not a construction of consecutive primes.

## Concrete movement price

The source cut uses 345744867380 visits; its half is 172872433690, and its threshold is 172872095063. To move down from the neutral half to this threshold or below, the absolute signed imbalance must reach 677254. That needs at least 677253 crossed defect edges and displacement at least
```
(677253−1)·255255+1 = 172871959261.
```
The corresponding excess quotient cost over half the number of steps is D/2, at least 86435979630.5 on the lifted comparison (for 345744867379 steps, the excess over their floor-half is at least 86435979631). To move below the threshold needs two more units of signed imbalance. These are restrictions on routes that *change that much*; the neutral example already passes the lower cut and this does not by itself exclude a wall failure. Unlike [the exact three-loss lower endpoint](https://github.com/eliottcassidy2000/math/blob/1349abb92cf5386228e1ab43cc04a25669bb06f7/research/gilbreath-three-loss-explicit-lower-endpoint-2p2e34-composite-8e45.md), this is not a new physical prime-location bound.

The same lemma works for other half-cuts on odd synchronized wheels whenever the unique defect edge is not a legal backward edge. It differs from [the 96-site histogram trade](https://github.com/eliottcassidy2000/math/blob/73b90c71a54360c192a4092e000a4b5b6a16791b/research/gilbreath-wheel-second-blind-trade-and-minimal-even-mark.md), which has no ordered trajectory; [the Fourier variance across cuts](https://github.com/eliottcassidy2000/math/blob/41f075432ebe68f041a37f83afdee0bcc19b6250/research/gilbreath-synchronized-wheel-exact-fourier-variance.md), which prices an entire histogram; and [the signed transport floor](https://github.com/eliottcassidy2000/math/blob/6769ff262dccc943abf07b9728bfb726baef9632/research/gilbreath-synchronized-wheel-exponential-transport-floor.md), which assumes uniform occupation of the fixed wheel. Here the phase charge is deterministic for every legal marked walk.
