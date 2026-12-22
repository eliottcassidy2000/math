# Paired nonbinary zoom at alphabet 0–14

In the definition of F(B), a coarse word w must be represented by consecutive second absolute differences, with each symbol repeated twice except the last. The following finite certificate proves **25 ≤ F(14) ≤ 26**. The upper bound is the [universal offline ceiling](https://github.com/eliottcassidy2000/math/blob/341c826cceaa044e57f64fc01a95186571f0fd4e/research/gilbreath-zoom-universal-offline-cap-two-b-minus-two.md) (equivalently, the single-hole fixed-distance lift using the odd factor 7). The lower bound extends [Neményi’s alternating-max construction](https://github.com/eliottcassidy2000/math/blob/4b2487aec76fbc9a1e3f4eb035404b0ac80479b7/research/nemenyi-gilbreath-paired-zoom-exact-cap-twelve.md) to a 31-symbol witness at raw cap 24.

```python
mid = [7,10,8,11,8,10,8,4,7,10,8,4,8,5,5]
w = [14]+[x for q in mid for x in (q,14)]
target = [x for q in w[:-1] for x in (q,q)] + w[-1:]

def read(cap, target):
    sites = range(cap+1)
    pairs = {(a,b) for a in sites for b in sites}
    counts = []
    for q in target:
        pairs = {(b,c) for a,b in pairs for c in sites
                 if abs(abs(a-b)-abs(b-c)) == q}
        counts.append(len(pairs))
    return counts

assert len(w)==31
assert read(24,target)[-5:]==[6,6,6,8,0]
assert read(25,target)[-1]==292
```

Each pair is exactly a reachable oriented final pair, by induction on the literal read. The obstruction does not depend on reading the last symbol twice. This particular word is **not** a cap-25 obstruction.

## Exact two-ended splicing rule

Write P(v) for the ordered pairs reached from the full raw square after reading a literal (not doubled implicitly) word v. Reversing the raw tape reverses the second-difference word and swaps the two coordinates of the pair at the seam. Consequently a literal word u followed by reverse(v) is realizable if and only if P(u) intersects swap(P(v)). This is a meet-in-the-middle search with no loss of information. When working in coarse symbols, first double both halves literally and append a final dummy symbol if needed: the dummy ensures both tested halves are fully read. No cap-25 universal claim follows from a beam search.

Archive connections: [color-driven Ferrers seam memoization](https://github.com/eliottcassidy2000/math/commit/1b0bc7d3eb31c88b5849fda76dc26339f7c4d596) suggests remembering reachable pairs as the entire seam state; [grid reflection and tournament complement](https://github.com/eliottcassidy2000/math/commit/08ee889d45da7e757c0841986c32275effd75567) suggests separating physical height reflection from orientation swap; [Paley complementary 3-cycle partitions](https://github.com/eliottcassidy2000/math/commit/c41713d225b8bb9300d4450dc945f0ac10239edc) suggest testing for disjointness between named classes rather than comparing their sizes.
