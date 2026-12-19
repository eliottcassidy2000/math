# Every inherited Rule 30 block direction can be canceled on real trajectories

Combine the [stationary dyadic forcing identity](https://github.com/eliottcassidy2000/math/blob/e0c6002c1e53f7201a529536c2057043eebffb6d/research/fermat-rule30-stationary-dyadic-forcing-clock.md) with the [exact transparent staircase fronts](https://github.com/eliottcassidy2000/math/blob/a6c61ff7f53a972dfd671f71550858bf5edffe12/research/rule30-transparent-staircase-exact-defect-front.md). This is about observable center traces of deliberately specified mathematical initial rows, not the recovery of initial data.

Fix a cut a≥0, a power of two q, and a dyadic block length B≥a+3q with B>q. For each x=1,...,2q, take the pair of seeds consisting of all even sites from 0 through the largest even site strictly less than x, with versus without site x. All these seeds share the fixed single-cell stationary center forever. At the cut, let E_x be the XOR of the two actual rows reduced by spatial residues modulo 2q. Then the 2q vectors E_x form a basis of the full 2q-dimensional residue register. Consequently their images span all q of the inherited stationary lane directions from the earlier identity.

## Actual cut states form a basis

By the exact front formulas, at an even cut the pair differs at a+x alone, so the claim is a translation of the coordinate basis.

At an odd cut, writing e_i for the residue unit, an odd x gives E_x=e_(a+x−1)+e_(a+x), and an even x gives E_x=e_(a+x−2)+e_(a+x−1)+e_(a+x). Pair each odd x with the next even x. Their XOR is e_(a+x+1), always an odd residue. These give every odd residue once. With these cleared the odd-x vectors give every even residue. This proof works for q=1 too, even though two of the three terms can coincide modulo 2.

## The full forcing cancellation

All individual row supports at cut a lie within [−a,a+2q]. Apply the stationary dyadic identity to each and XOR. The observed center-lane difference is zero in every block. Hence for each pair the XOR of the two actual nonlinear source contributions is exactly

    1_{v₂(j+1) even} P(E_x),

where P is the q-lane inherited projection. The P(E_x) span all lane directions because the cut vectors are a basis and P has rank q.

In particular *every nonzero linear combination of lane reads* has some pair of genuine trajectories where that combination picks up a nonperiodic old term and an equal nonperiodic new term despite identical observed traces. This is a span of pairwise responses, not a claim that every vector is attained by a single pair, or that the prize center is periodic. A proof of its nonperiodicity must exploit a property of the forcing for the fixed seed, not the inherited clock or even a linear change of its q-lane coordinates alone.

## Direct checks

For q in {1,2,4,8,16,32}, a=0,...,8, each x=1,...,2q, choose the least power B≥a+3q. Evolve both rows directly with `step(w)=L(w) XOR (w AND (w>>1))`, taking site zero at bit 4096 and `L(w)=w XOR (w<<1) XOR (w>>1)`. Separately propagate the cut discrepancy by L, and propagate an initially zero register by L with the XOR of the two actual product rows at each step. For the first eight blocks XOR each of the three center streams by the q time lanes. In 9,072 pair-block checks the observed lane difference was zero, the linear and forced lane vectors were equal, and each equaled its first-block value times the claimed valuation indicator. Binary elimination verified ranks 2q and q at all 54 choices of cut and lane size. No assertion beyond the proof hypotheses is inferred from this replay.
