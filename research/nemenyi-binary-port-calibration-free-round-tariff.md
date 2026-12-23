# Binary leaf ports: initial offset calibration is often FREE

Consider the complete binary rooted height-h tree, target a depth-h leaf, all vertices available as probes. Normalize as before to LCP(p,x)+a mod Q with Q=m/gcd(m,2), where a is a common unknown shift; subtract known absolute height and probe depth and invert the nonzero factor -2 on its image. Differences from the first normalized observation remove a. At equal depth, exact integer distances with known offset are the strongest oracle. Its worst-case h-probe bound and finite-round tariff are the independent lower bounds here.

## Full feedback theorem, unknown offset

For Q>=2 and h>=1 the exact worst case is

- Q=2: h+1.
- Q=3 or 4: 3 for h=2, 2 for h=1, h for h>=3.
- Q>=5: 2 for h=1, h for h>=2.

In particular the binary claim of a universal h+1 calibration cost is too high. A first read alone has no information, but the next read can calibrate and learn multiple levels at once.

Proof. Exact integer-known-offset lower bound h: on a binary branch each failed probe can force the untouched sibling branch, losing one level. For Q=2, first read is arbitrarily shifted and each later read has at most two outcomes, so 2^h leaves need h further reads; root calibration followed by h membership tests attains this. For h=1 first read has no information, two reads attain. For h=2 and Q<=4, if Q<4 information after first read is not enough; for Q=4, two probes would require four distinct residues. If probes in different root branches, their LCP differences are among +/-1,+/-2, and if both probes are depth2 the +/-2 collide; shallower probes have fewer than four distinct differences. If probes in the same root branch the opposite two leaves coincide. A root probe first similarly gives at most 3 distinct next outputs. Three suffice by calibration and two membership tests.

For Q>=5, at a height-two prefix, probe 00 and 10. Their ordered difference has four distinct possibilities -2,-1,1,2, giving BOTH target bits and hence the common offset. Continue with single calibrated child probes. The prefix is valid even when the actual leaf lies deeper than depth two because its LCP with either probe depends only on that prefix.

For Q=3,4 at height-three there is an exact three-read, two-batch prefix certificate. First probe 000 and 100. Let r be LCP(100,x)-LCP(000,x) modulo Q. Choose the third probe as follows (entries ordered by r=0,...,Q-1):

    Q=3: 0,110,010
    Q=4: unused,110,root,010

For each fixed r, the third normalized read minus the first produces distinct residues on its remaining possible target prefixes. Q=3 partitions into 2,3,3 possibilities; Q=4 into 0,3,2,3. This can be checked on the eight prefixes directly. The prefix and shift are recovered in three reads; then continue one calibrated child probe per level. This proves the full theorem, including all moduli and heights.

## Exact finite-round tariff, most moduli

For Q>=3 and known shift, the exact integer binary tariff transfers to residues: with at most R<=h batches, write h=aR+s, 0<=s<R. Cost (R+s)2^(a-1); for R>=h cost h. Lower bound follows from the stronger exact oracle's [binary finite-round theorem](https://github.com/eliottcassidy2000/math/commit/18d8d47a9c8db28221f7c3ee95fc4503c6cfba96). For the upper bound partition levels into balanced chunks. A width-k chunk needs exactly 2^(k-1) fixed probes, one leaf in each bottom sibling pair. Sibling targets differ at the probe in their sibling group. For distinct sibling groups with mutual LCP t=k-2, that probe has LCP k or k-1 versus t, a nonzero difference mod Q. If t<=k-3 a probe in a cousin group has LCP k-2 versus t, so the two differences cannot both be zero modulo Q>=3. Thus chunk recovery is exact.

For unknown shift the SAME finite-round tariff holds:
- Q>=5, all h>=2 and R>=1.
- Q=4, all h>=3 and R>=1.
- Q=3, all h>=3 and R>=1 EXCEPT h=2R, R>=2 (there the result here is within one read of the lower bound). At h=4,R=2 the +1 is necessary by finite exhaustive search.

Proof: in a fixed chunk of height k>=3 the same bank resolves unknown shift, because for targets in different sibling groups with t<=k-3 the own-group and cousin differences are distinct modulo Q; with t=k-2 an outside-group probe supplies zero, distinct from the nonzero own-group difference; for siblings the outside probe supplies zero too. Height-two chunk needs only two probes if Q>=5 as above. Once prefix is identified, its exact LCP with the first probe is known, so a is read off immediately. For Q>=5 use a chunk of size at least two first (if R>=h use h-1 batches with one chunk of size two, no extra cost). If Q=3,4 and h>2R, some balanced chunk has size >=3, put it first. If R<h<2R, there are chunks of sizes 1 and 2; replace one of each by the three-read two-batch prefix certificate. The cost is exactly 3, unchanged. This also covers R>=h by using h-1 batches. If h=2R>=4, Q=4 has a four-read two-batch height-four prefix: first probe 0000 and 1000, r=second LCP-first LCP mod4, then take the two probes below:

    r=0: root,0
    r=1: 1100,1110
    r=2: 0010,1010
    r=3: 0100,0110

For each of the four first transcript cells, the pair of additional normalized differences is injective (16 prefixes checked). Hence this replaces two size-two chunks without extra cost. For Q=3,h=2R, replacing two size-two chunks by size-three and size-one chunks costs just one extra read; the general equality/strictness beyond R=2 remains open here.

Checks: for h=1..5, Q=2..9 exact minimax over all posterior masks, first-probe depth representative 0..h, agrees with the full-feedback formula. For h4,Q3, exhaustive finite-round check of every possible first set of 1,2,3 probes, followed by every second set of size <=4-k in each transcript cell, finds no four-read strategy. Reproduce using:

    V = all binary addresses length <=4
    L = all binary addresses length 4
    for k in 1..3:
      for P in k-subsets(V):
        a = first(P)
        signature(p,x) = (LCP(p,x)-LCP(a,x)) mod Q
        partition L by signature vectors for P
        accept P iff for EVERY cell I there exists B subset V, |B|<=4-k,
          such that signatures of B separate all x in I.
    no accept at Q=3; the displayed certificate accepts at Q=4.

Repeated probes cannot improve noiseless strategies. Single batch of four cannot resolve 16 leaves because sibling pairs force at least eight probes. This finite test is not used in the full-feedback theorem.

## Archive roots

- [Cross-field A000568 dictionary](https://github.com/eliottcassidy2000/math/blob/9f65a78112db21d59ea1dcfe068d855499cf6bdb/05-knowledge/results/cauchy_a000568_cross_field_dictionary_20261211.md): tracking the same offset rather than just a residue clock; here a short prefix recovers both branch and offset.
- [Exact/noisy trace release intake](https://github.com/eliottcassidy2000/math/commit/df60d6dc2ec120b633ef68d7a45da0f6cec0f398): exact injectivity and numerical robustness differ; the prefix table is an exact no-error observer, not a stability assertion.
- [Rule30 odd-characteristic fifteen-cell entropy assay](https://github.com/eliottcassidy2000/math/blob/5bb534e6cb16c0c35401414a1089bf18765aee76/05-knowledge/results/cauchy_rule30_odd_characteristic_15_entropy_20261211.md): different finite characteristic changes the local read schedule while preserving the underlying address. No binary Rule30 center conclusion.

The clipped histogram gluing theorem concerns fixed noisy banks, not adaptive errors: [related result](https://github.com/eliottcassidy2000/math/commit/d6ee0b6251b8e55deb5ecfbef6c9fcf5ed7271a1). This proof is confined to complete binary port trees, not a Collatz or Moore57 proof.
