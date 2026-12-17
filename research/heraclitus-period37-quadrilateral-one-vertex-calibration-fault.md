# One sheet calibration fault defeats quadrilateral location

[The clean 37-clock calculation](https://github.com/eliottcassidy2000/math/blob/f8b687fee1c2a6eb9227db07d3303b773c71391e/research/heraclitus-period37-quadrilateral-sheet-gauge-location.md) gave two perfect unordered-bag gauges, interchanged by Frobenius. Here a calibration fault means that the chosen upper sheet at one vertex is wrong. This is a cut error: it toggles two incident signs when the vertex belongs to the observed square. It is not one arbitrary edge-sign error, and literal consistent renaming of vertices is not a fault. The rooted comparison motivating this distinction is [Kaczynski's K4 trace code](https://github.com/eliottcassidy2000/math/blob/4a4913a5531c24b8aa9029a97034142a98e39cfb/05-knowledge/results/kaczynski_rooted_fourth_trace_cut_code_20261212.md).

**Worst case.** In either perfect bag gauge every one of the 18 possible single-vertex changes breaks injectivity: nine changes cause 25 double-location bags, the other nine cause 43. Frobenius swaps these groups as it swaps gauges. More strongly, if the wrong vertex is unknown, **every pair of locations with the same color report and lift type has indistinguishable possible outputs**. That is 342 bag pairs and 252 cyclic pairs, independent of the choice of nominal gauge. Opposite lift types stay distinguishable.

## The five words in an eight-word class

On the four distinct colors of a collision, strip the nominal signs. The allowed changes are the four two-sign cuts at the four vertices, or zero when the bad vertex is off-square. Thus each candidate has five possible outputs, all in the same total-parity class of just eight words. Equal-lift cousins necessarily overlap in at least two words. This argument is not a finite search and applies to any two such squares in any signed double cover.

More exactly let J be the all-four mask and P either opposite pair of colors in the square. Its five changes are the complement, in the even subgroup, of H\{0}, where H is spanned by J and P. If the two nominal sign assignments differ by delta and have the same lift type, their output overlap is
```
2 + | (H_left without 0) intersect (delta + (H_right without 0)) | .
```
In the two clean bag gauges the overlap sizes 2,3,4 occur on 153,45,144 pairs respectively. In particular, with an equally likely candidate in a given pair and an exactly one uniformly chosen bad vertex among 18, each shared word gives Bayes error 1/36: the clean reports are distinct, so one side always has only one bad vertex producing that word. Averaging equally over these 342 pairs gives 113/1368 conditional error. This is not a frequency prediction for genuine prime data.

## Exact replay of the finite counts

Use the generation of D from the [clean gauge replay](https://github.com/eliottcassidy2000/math/blob/f8b687fee1c2a6eb9227db07d3303b773c71391e/research/heraclitus-period37-quadrilateral-sheet-gauge-location.md#replay), which stores a color-to-(edge mask, native sign) map. After building D in each mode:

```python
from collections import Counter
for g in (70844,105457):
    counts=Counter(); broken=Counter()
    for F in D.values():
        if len(F)!=2:continue
        (v,A,p),(w,B,q)=F
        if p!=q:continue
        colors=sorted(A)
        def signword(T,u):
            return sum((T[k][1]^((T[k][0]&u).bit_count()%2))<<i
                       for i,k in enumerate(colors))
        R=[signword(A,g^(1<<i)) for i in range(18)]
        S=[signword(B,g^(1<<i)) for i in range(18)]
        assert signword(A,g)!=signword(B,g)
        counts[len(set(R)&set(S))]+=1
        broken.update(i for i,(a,b) in enumerate(zip(R,S)) if a==b)
    assert counts==({2:153,4:99} if ordered else {2:153,3:45,4:144})
    assert Counter(broken.values())==({24:9,26:9} if ordered else {25:9,43:9})
```

The finite failure is in location recovery, not cycle parity. It does not address a separate extra-frame read or independent damage to a measured edge.
