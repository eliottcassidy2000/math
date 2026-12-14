# The mod-7 drift grammar forces mixed-period drift divisible by 210

The [mod-3/5 drift veto](https://github.com/eliottcassidy2000/math/blob/cf66f7b23fb4b507d0a953dbe0f565e5f634fdd9/research/gilbreath_periodic_sign_drift_mod35_veto_20261214.md) used a census with 7 through period length 26. The mod-7 center graph replaces that finite census by an all-length result.

**Theorem.** If a repeated mixed word of full gap changes ±2 has nonzero net full-gap drift d and survives the 3, 5 and 7 wheels indefinitely, then **210 divides d**. A mixed positive-drift word consequently has length at least 107. In particular, seven copies of any shorter mixed nonzero-drift word force a composite in a run of prime labels larger than 7, whatever the initial gap. This is only the periodic subclass.

## All two-sided walks of the 7-center graph

Use the phase completion from the earlier note. If 7 divides the period length l but not d, an affine phase covers all residues. Otherwise, assume 7 divides neither l nor d. A completed phase is a translate of aQ, where a=d/(2l), Q={0,1,2,4}, and a is nonzero. Translate the missing residue to zero and divide phase centers by a. The allowed scaled centers are exactly S={1,2,4}. With s equal to the sign of a full gap change, the phase recurrence is
```
(x,y) -> (y,2y−x−2+2s/a)   in F_7,     x,y and the new coordinate in S.
```
It has nine states. Up to swapping the input signs (a→−a), a=1,2,3. For a=1 the only recurrent pieces are the three constant loops. For a=3 there is no recurrent piece. For a=2 the entire cyclic part is two return loops at 41: the three-edge 41→14→44→41 labeled +−−, and the six-edge 41→12→22→21→14→44→41 labeled −++−−−. The additional edge 42→24 lies on no cycle. These statements are obtained simply by iterating the displayed transition over nine pairs and two signs.

Both loops have average sign −1/3. Positive drift therefore uses a=−2 and the sign reversals A=−++ and B=+−−+++. A cyclic sign word may be rotated to a return hub without affecting wheel admissibility. Every mixed positive-drift survivor with 7 not dividing d must therefore be a concatenation of A and B.

## The two-label mark at 3 collapses the grammar

Work with half the label offsets and the half-gap h modulo 3. If x denotes the current half label, each sign step s updates (x,h) to (x+h,h+s); keep only nonzero x throughout. Multiplying by 2 is invertible mod 3, so this is the same label veto. On the six initial states (x,h)∈{1,2}×F_3 the only surviving complete-block transitions are
```
(1,0) --B--> (2,2)
(2,0) --A--> (1,1)
(2,2) --A--> (1,0).
```
The only recurrent block grammar is BA repeated. Its literal nine-sign period has full drift 6, and is mixed. The earlier mod-3/5 rigidity says it cannot survive both wheels (its integer primitive period can only be shorter, and it fails already as a nine-sign period). This contradiction forces 7|d. Together with 30|d it gives 210|d. Negative drift follows by negating the residue tape and all signs.

A positive full drift ≥210 means net sign sum ≥105; mixedness requires at least one minus, so l≥107. Repeating seven times visits every period counter mod each of 3,5,7. Whenever the infinite word fails one wheel, these copies already expose the bad residue. The mechanism is a finite signed-state dictionary: Rule 90 sees the all-one cold magnitudes, while modular centers retain turns; imposing a second wheel collapses a branching six-state graph to one periodic word.
