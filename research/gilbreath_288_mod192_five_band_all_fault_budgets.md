# All fault budgets for the five-band mod-192 guard

Euler's [mod-192 reduction](https://github.com/eliottcassidy2000/math/blob/8dfd9aedf4f5763fe1b0799274857bf81f4626f3/research/gilbreath-288-mod192-one-lie-named-label-six-reads.md) gives five ordered nonempty bands with verdicts +,−,+,−,+. Each named label reads a threshold, and the four physical cuts distinguish the bands. For e wrong replies and z erasures, allowing repeat reads of a named site, the exact costs are
```
adaptive: 3e+3+z
fixed:    4(2e+z+1).
```
This is perfect membership classification on all 545 placements. If repeats are forbidden, adjacent placements at a verdict boundary differ at only one physical label, so no scheme classifies them all under even one erasure. That fresh-read question is distinct from having all four cuts available repeatably.

## A potential that yields the adaptive algorithm

For each band i keep its remaining compatible lie allowance b_i; an inconsistent reply subtracts one and a negative band is deleted. Stop when at most one verdict is represented. For any surviving opposite-verdict **pair** give it score sum(b_i)+1. For any surviving ordered **alternating triple** give it score sum(b_i)+2. Let P be the maximum of those scores, zero if none. If all five survive, put
```
L=b_1+b_2+b_3, R=b_3+b_4+b_5,
F=max(P,min(L,R)+3).
```
If at most four survive put F=P. Initially F=3e+3. Each non-erased reply can be made to lower F by at least one.

*With at most four bands:* cut across every pair or triple with maximal score. Such a cut exists: the intervals of possible cuts for all maximizers intersect pairwise, hence have a common cut. If two such intervals are disjoint, either a pair on one side can be extended with an opposite-colored band from the other span to an alternating triple (strictly larger score), or both are alternating triples. Disjoint cut intervals of two triples require at least five distinct bands, even if they share an endpoint. Crossing every maximizer forces at least one loss in each on either reply.

*With all five:* if L≥R, cut between bands 2 and 3; otherwise reflect. All alternating triples cross this cut except (3,4,5). On the right reply that triple is unchanged, but its score R+2 is at most F−1 since L≥R. On the left reply it loses three. Any opposite pair that does not cross is extended by a third band in the old five-band state, so its unchanged score is already at most F−1. If all five still survive, the extra term min(L,R)+3 also drops as needed: on a left reply both L and R decrease by at least one; on a right reply the new extra term is at most (L−2)+3=L+1≤F−1. If a band was deleted, the extra term disappears. Ignoring erasures costs at most z more.

## Matching lower bounds

With three alternating bands, the middle can give the honest reference replies. Each of the two neighboring alternatives differs from that reference only at its own boundary cut. On the reference path both cuts need at least e+1 reads before stopping. Just before the last reaches e+1, at least 2e+1 reads have been made, exactly e of them at that last cut. For e more reads answer as the corresponding neighboring band would. Both that band and the reference still fit at most e lies, and another read is necessary. Thus three bands require at least 3e+2 reads. With five bands, any first threshold has a side with at least three consecutive alternating bands. Give its honest reply and restrict to such a triple, retaining the full lie budget. This forces 3e+3. The adversary can erase the first z queries instead, giving the additive z.

For the fixed lower bound, each of the four adjacent opposite-verdict pairs differs at its own boundary, and nowhere else. That boundary must occur at least 2e+z+1 times. Repeat each boundary that often and use separate majorities. The proof concerns this local guard decision, not a cap on the infinite prime array.
