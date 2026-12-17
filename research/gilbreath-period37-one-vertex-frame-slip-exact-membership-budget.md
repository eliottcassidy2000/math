# Period 37: one sheet-frame slip and the sharp membership budget

This is a fault in the physical choice of sheet at one unknown quotient vertex, not one mistaken reported edge sign. It extends the [calibrated 37-clock quadrilaterals](https://github.com/eliottcassidy2000/math/blob/f8b687fee1c2a6eb9227db07d3303b773c71391e/research/heraclitus-period37-quadrilateral-sheet-gauge-location.md). The input ideas were the [rooted K4 cut code](https://github.com/eliottcassidy2000/math/blob/4a4913a5531c24b8aa9029a97034142a98e39cfb/05-knowledge/results/kaczynski_rooted_fourth_trace_cut_code_20261212.md) and the atlas distinction between [choosing a sheet and knowing its stability radius](https://github.com/eliottcassidy2000/abstract-structures/blob/main/cards/marked-ray-escape/gilbreath-signed-cycle-smith-and-sheet-radius.md).

**Result.** Either calibrated bag frame, 70844 or 105457, loses location after *any* single vertex is flipped, even if the altered frame is known to the decoder. The 18 one-vertex changes yield nine frames with 25 collisions each and nine with 43 each. But the lift type is unchanged.

For an *unknown* slip of at most one vertex, a fixed bank of **nine** noiseless vertex-membership reads is necessary and sufficient to recover location. With one erased membership the sharp count is **14**; with one wrong membership it is **17**. If memberships can be chosen after seeing the bag, one noiseless membership is necessary and sufficient in the worst case. These membership reads are independent of the faulty frame. Colors themselves are trusted.

## Cut-ball calculation

Every two-candidate color bag has four distinct colors. A vertex switch toggles the pair of incident colors, so the difference of two possible words from *one* location is the sum of two such stars and has even weight. To compare different locations, let the four colors form a common named coordinate set. The two single-slip error sets consist of zero and the four adjacent pairs for each candidate's own cyclic order. Their sum is the *entire even subspace*: each set contains four of the six pairs; any pair excluded from both is the XOR of one adjacent pair from each (the two orders then coincide as undirected adjacency relations). The all-four vector is the sum of complementary adjacent pairs, which exist across the two sets because both have size four. Thus two locations share a possible faulty report **iff they have the same lift type**, regardless of the nominal frame. This comparison allows the hidden slip to be different in the two explanations of a received report, as required for decoding with an unknown calibration.

The exact census has 486 two-candidate bags, 342 of them same-lift. Their vertex symmetric differences are nonzero: sizes 4,6,8 occur with multiplicity 288,18,36 among the 342 pairs, and there are 198 distinct difference sets. A fixed membership bank must intersect each difference in at least 1,2,3 positions, respectively, when membership has zero faults, one erased bit, or one wrong bit. Necessity follows by using a shared faulty bag and then erasing or splitting the membership disagreements. Sufficiency is the same distance condition in reverse. For zero faults an optimal bank is {3,4,6,7,11,12,13,14,15}. The numbers of optimal banks at demands 1,2,3 are 54,108,18. In the adaptive clean case there are at most two candidate locations after reading the bag; any site of the nonempty symmetric difference distinguishes them.

For the known altered frame, a concrete collision after flipping vertex 1 in frame 70844 is (1,2,11,5) versus (5,11,6,18), with bag colors (22,89,128,157). The full test is the cochain evaluation below. This is a distinction between sign corruption and frame corruption; it gives no new unconditional bound on actual prime-gap rows.

## Reproducible enumeration

In the [original gauge replay](https://github.com/eliottcassidy2000/math/blob/f8b687fee1c2a6eb9227db07d3303b773c71391e/research/heraclitus-period37-quadrilateral-sheet-gauge-location.md#replay), run in bag mode. In the loop over pairs, immediately after appending L to rows, collect `S.add(mask(v)^mask(w))` into a new empty set S. After that loop run:

```python
assert len(rows)==342 and len(S)==198 and 0 not in S
for g in (70844,105457):
    c=[sum(all(((z & (g^(1<<i))).bit_count()%2)==b
               for z,b in L) for L in rows) for i in range(18)]
    assert sorted(c)==[25]*9+[43]*9
for demand,want,count,witness in [(1,9,54,31852),(2,14,108,65021),(3,17,18,131071)]:
    for n in range(19):
        good=[mask(A) for A in combinations(range(1,19),n)
              if all((mask(A)&b).bit_count()>=demand for b in S)]
        if good:break
    assert (n,len(good))==(want,count) and witness in good
```
