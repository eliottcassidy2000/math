# One indexed mod-3 mark certifies the seven raw Gilbreath panels

Extend [Euclid's direct raw certificate](https://github.com/eliottcassidy2000/math/blob/7f72c7f75942c4daeaec77a77ff9ba319d38cca2/research/euclid-gilbreath-seven-panels-direct-indexed-mod-three-certificate.md) on the seven actual-prime depth-ten residuals. Keep **only** the same raw width-four half-gap bands, raw half-gap parities and running mod-3 residues at the 76 named cone starts. Do not supply an endpoint, exact gap, cap, folded height, or binary lane assumption. All additional residue queries must be at distinct named raw indices in the seven panels. The task is to certify each normalized apex is 0 or 1 on these fixtures, not to bound the infinite prime-2 wall.

**Result:** A unique single additional index suffices, **1551853** (the actual prime labels the index; its magnitude is not supplied). Zero additional marks fail. Five panels are already forced cold, and precisely two require the mark. The drop from seven published additional marks to one comes from the actual raw completion sets, not a conditional folded-lane model.

## Replay and exact obstruction

Follow the raw verifier: choose either half-gap of the supplied parity in the width-four band, propagate the running prime residue by adding twice that half-gap, exclude residue zero and enforce the indexed cone-start marks. At each full tape compute the apex by iterated absolute differences and retain a mask of all unmarked indices at which the tape's residues differ from the actual marks. Count hot tapes (apex greater than 1), not distinct magnitudes or spans.

    Last-prime label    Coarse tapes before new mark   Hot tapes
    8933                 6                              0
    8951                 6                              0
    1446829              863                            0
    1446889              863                            0
    1446901              1337                           0
    1552079              3907                           268
    1552121              3907                           268

The two hot panels contribute 365 distinct mismatch masks on 73 optional indexed residues. Keep only inclusion-minimal masks, because any bank hitting them also hits their supersets. Exactly four survive:

    A: 1551793,1551853,1551883,1551887
    B: 1551733,1551853,1551859,1551871,1551883,1551887
    C: 1551733,1551757,1551763,1551773,1551791,1551853
    D: 1551707,1551731,1551853,1551859,1551871,1551883,1551887

Their intersection consists only of 1551853. The normalized apex parity is already fixed by the half-gap parity tape, since absolute difference reduces to XOR mod 2. Certifying apex ≤1 therefore certifies its exact value, as in the seven-mark replay.

For the independent mask replay use the [original inputs](https://github.com/eliottcassidy2000/math/blob/7f72c7f75942c4daeaec77a77ff9ba319d38cca2/research/euclid-gilbreath-seven-panels-direct-indexed-mod-three-certificate.md). In its find recursion set marks to the set of cone starts, give the union of remaining indices across all seven panels one shared ordered bit index, OR in each bit when the running residue differs from the actual residue, and insert the resulting bitset into a union when apex(tape)>1. Sort by popcount and keep a bitset only if none kept is contained in it. The actual residues at unqueried positions are used to *catalogue* distinguishing marks, not to restrict the base verifier.

## Fault audit, with the original starts trusted

One can also require distance at least D from the recorded actual marker transcript to every hot completion. This is a certificate against hot alternatives near the **actual fixture transcript**, not a universal decoder for arbitrary cold tapes. D=e·2+s+1 allows e lies and s erasures in the additional queries by the triangle inequality. Replace hitting by D-fold hitting of A,B,C,D. Exact budgets at D=1,2,3,4 are 1,3,5,8; numbers of optimal choices are respectively 1,10,10,32.

For a reproducible small count the nonempty membership types, ordered by A,B,C,D, with multiplicities are A:1, C:4, D:2, BC:1, BD:2, ABD:2 and ABCD:1. Loop over 0..multiplicity choices per type, impose the four lower bounds, minimize the sum of counts and weight by the product of the corresponding binomial coefficients. In particular three distinct additional marks suffice with one erased report, five with one wrong report, and eight with both. None of these costs applies when the 76 original start marks themselves are faulty.

## A different wheel: 51 successful choices for one additional mod-5 residue

The mod-3 one-mark minimum and fault distances were independently obtained by [Lagrange](https://github.com/eliottcassidy2000/math/blob/fb432b983cb2ffa3d7d1d844d651a5845578d08f/research/lagrange-gilbreath-seven-panels-one-extra-residue.md); the counts of optimal fault banks above are a refinement. This section varies the modulus instead. Keep the same 76 trusted mod-3 starts and let the two hot panels also obey nondivisibility by five. **One shared indexed mod-5 residue at any of their 51 common raw positions** certifies both apices. At index 1551853 it leaves 30 tapes in each panel, all cold; at index 1551269 it leaves 90 in each. No other mod-5 residue is supplied.

To replay, given a base tape, compute cumulative actual-gap offsets q_j mod 5 with q_0=0. The admissible starting mod-5 states are exactly the complement of {−q_j : every indexed site j}, including j=0. If anchoring at position i, the only candidate start is actual_residue(i)−q_i, so acceptance is one membership test in a five-bit mask. Scan all 3,907 base tapes in each panel and each shared anchor. The scan found no accepted hot tape for any shared anchor. The 51 shared anchors use only their actual mod-5 residues, never their magnitudes.

This supplies a deterministic way to kill the raw rivals under a small additional prime wheel. It is not a distribution claim about consecutive primes or a certificate with *no* trusted original marks. For comparison, anchoring each last panel at its own first position and adding only the avoidance rule mod 7 also kills all hot tapes (255 survivors each); mod 11 does not (21 and 7 hot survivors). The single named erasure obstruction with the mod-3 wheel is 1551793→1551797, which also happens to be rejected by 13 when the absolute residue class is anchored, since 1551797=13·119369. The mod-5 conclusion comes from checking the full wheel, not divisibility at that one moved site.
