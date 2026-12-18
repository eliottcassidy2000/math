# Any sixteen-coordinate six-symbol rainbow cover needs at least thirteen balanced coordinates

[The anchored optimum is 22](https://github.com/eliottcassidy2000/math/blob/d2030606bc0e2771925212273f0f969dc443008f/research/heraclitus-senary-rainbow-anchored-exact-22.md); the [point-incidence refinement](https://github.com/eliottcassidy2000/math/blob/9ff95947df9d12cce2f4e9ea73b8ecd9df74d008/research/rainbow-menu-six-symbol-anchored-width-22-23.md) makes the lower bound valid even with unbalanced anchored coordinates. The unrestricted bracket stays 16–22, but a size-16 candidate has the following bounds:
```
number b of balanced coordinates    13    14    15    16
largest balanced cut multiplicity h 6–7   6–8   5–9   5–9
```

Add one marker to the eleven menu positions. A balanced coordinate is a perfect matching on twelve vertices; every cut has six vertices on each side and is identified with its shore not containing the marker. There are 462 cuts. Balanced coordinates cover 32 each; an unbalanced coordinate covers at most 24. If there are b balanced coordinates in a cover of width 16, their internal redundancy D (sum of multiplicity minus one over cuts they cover) is at most 8b−78. Every balanced pair shares a cut, so D≥b−1 if b>0, and b=0 is impossible by capacity. Hence b≥11.

Let h be the maximum multiplicity of any cut in the balanced subbank. Since each cut with multiplicity r contributes binom(r,2)≤h(r−1)/2 pairs, h≥ceil(b(b−1)/(8b−78)). Fix an attaining cut A.

The distance-two and distance-three shells around A have 225 and 200 cuts. A matching crossing A contributes 15 and 10 to them. For a matching that has j internal edges on each side of A, pair up those endpoints and independently choose their colors; the six minus 2j crossing edges then supply the remaining flips. The shell contributions for j=1,2,3 are respectively (16,12), (16,16), (0,32). At distance three take half the oriented count since either shore is equally close to A.

Even before subtracting overlaps, the two shells have capacity at most
```
25h+32(b−h)+24(16−b)=384+8b−7h.
```
For b=11 the pair bound gives h=11; for b=12 it gives h≥8. Both cases have capacity at most 424, below the required 425.

If at least one matching has j≥2, all its crossed cuts lie in the two middle shells. This matching intersects each other balanced matching, so the total redundancy *in these shells* is at least b−1: count every other matching at one of its intersections with the chosen matching. Thus capacity there must be ≥425+b−1, forcing h≤b−6. If every noncrossing balanced matching has j=1, their individual capacities are only 28 in the two shells. In that case 425≤384+4b−3h, which gives stronger bounds than h≤b−6 for b=13,…,16. This also covers the case with no noncrossing matching.

Only b=16,h=10 needs one more check. The combined capacity before overlaps is 442, just 17 above the target. A j=1 matching would cost four, below the mandatory redundancy 15, so all six noncrossing matchings have j=2 or 3. At least five must have j=2 to cover the distance-two shell, and six such would leave the distance-three shell short (196). Exactly five have j=2 and one j=3. Then the latter forces at least 15 overlaps in the distance-three shell alone, but its total capacity there is 212, only 12 above the target. Contradiction.

No enumeration or restriction on the unbalanced partitions enters the proof beyond their 24-cut capacity. This reduces the unrestricted size-16 search but does not settle it or realize the model with prime phases.
