# Three 37-clock frames correct a shared hidden sheet switch; two cannot

On the signed period-37 quadrilateral clock, choose k sheet frames before reading the object's color report and its k color-labelled sign reports. In a given reading, all k frames are perturbed by the **same unknown** vertex sheet-switch mask. The clean location includes the original names and original signs. For either cyclic color words or unordered color bags:

- Three frames suffice against an arbitrary common switch mask.
- Two frames do not suffice even if the common mask is restricted to zero or a single vertex.
- With three frames, measured relative to a baseline frame, the sharp total number of switched vertex names across the two incremental masks is six. Masks {1,2,3} and {7,8,13} work for both color reports. Complementing an incremental mask changes no readings and we price its cheaper representative.

This is a common calibration fault, not one independent sign flip or independent drift in each frame. Raw edge signs are observed by trusted color labels; colors themselves are never corrupted.

## Why the fault disappears, and why two frames fail

Use [Heraclitus's signed location census](https://github.com/eliottcassidy2000/math/blob/f8b687fee1c2a6eb9227db07d3303b773c71391e/research/heraclitus-period37-quadrilateral-sheet-gauge-location.md). Every nontrivial color fiber has two candidates and four distinct colors. A candidate x has native four-sign vector s_x and linear endpoint map A_x on vertex gauges. Writing the common unknown switch as e and the chosen increments as h_j, its jth sign vector is s_x+A_x(e+g+h_j), where g is the baseline and h_0=0. The XOR of two reports cancels e, g and the native s. The total cycle sign distinguishes opposite-lift candidates without any calibration. A same-lift pair x,y is distinguished by a difference frame if (A_x+A_y)h_j is nonzero.

For necessity, on each quadrilateral, zero and its four individual vertex switches give **five distinct even-weight vectors** on its four named colors. Each set is therefore more than half the even-weight group of size eight. For candidates x,y of the same lift, the baseline sign vectors have the same total parity. Their two five-element sets of realizable baseline reports necessarily intersect (even when the color orderings differ). Thus if every difference frame is silent on their pair, all reports are jointly ambiguous. This is a worst-case decoding argument: the unknown bad vertex need not be the same in two rival explanations of a transcript, but it is the same across all frames within each explanation.

## Exact arithmetic on the finite clock

Among the 252 cyclic and 342 unordered same-lift pairs, the minimum count on which a single homogeneous difference mask is silent is respectively 7 and 17; in both cases 18 masks achieve the minimum up to global reversal. These are **homogeneous** constraints: a mask that separates all candidates in a single fault-free gauge need not separate them as a *difference* frame. Thus one difference frame cannot suffice.

For two increments there are no successful unordered mask pairs of aggregate support less than six. At six there are 2,787 successful mask pairs for cyclic reports (108 of support split 1+5, 1,350 of split 2+4, 1,329 of split 3+3). For unordered reports there are 459 pairs (216 of split 2+4 and 243 of split 3+3). The same example 7 and 4288 in mask notation works in both cases.

Here is an independent check of all stated minima from the four (linear mask, native offset) records per pair emitted by the linked census. Feed its Python output directly; offsets aren't needed for the homogeneous tests. Bit i−1 is vertex i and vertex 18 is normalized to zero.

```python
import sys
inp=iter(map(int,sys.stdin.read().split()))
N=1<<17
pop=int.bit_count
G=[[] for _ in range(7)]
for g in range(1,N):
    w=min(pop(g),18-pop(g))
    if w<=6:G[w].append(g)
def quiet(g,r):
    return not any(pop(g & v)&1 for v in r)
for n,want_min,want_hists in [(252,7,[108,1350,1329]),
                              (342,17,[0,216,243])]:
    assert next(inp)==n
    R=[tuple(next(inp) for _ in range(8))[::2] for _ in range(n)]
    mins=n+1; count=0
    for g in range(N):
        hits=sum(quiet(g,r) for r in R)
        if hits<mins:mins,count=hits,0
        if hits==mins:count+=1
    assert (mins,count)==(want_min,18)
    assert all(not (quiet(7,r) and quiet(4288,r)) for r in R)
    for total in range(2,7):
        hist=[]
        for wa in range(1,total//2+1):
            wb=total-wa
            h=0
            for a in G[wa]:
                unresolved=[r for r in R if quiet(a,r)]
                for b in G[wb]:
                    if wa==wb and b<=a:continue
                    if not any(quiet(b,r) for r in unresolved):h+=1
            hist.append(h)
        assert hist==(want_hists if total==6 else [0]*len(hist))
```

Archive parallels: [rooted fourth-trace tournament cuts](https://github.com/eliottcassidy2000/math/blob/4a4913a5531c24b8aa9029a97034142a98e39cfb/05-knowledge/results/kaczynski_rooted_fourth_trace_cut_code_20261212.md) make one wrong vertex affect a cut, not one coordinate. [Relative frames in dyadic runner tensors](https://github.com/eliottcassidy2000/abstract-structures/blob/e43bb22c84ecef31a1c80a3b9fdb99e6746ab4e2/abstract-concepts/coherent-dyadic-tensor-cover-and-well-founded-recursion.md) motivate matching the physical source across observations. [First-passage carry interfaces](https://github.com/eliottcassidy2000/math/blob/820d0c98934f26f947b0cded2beda52d7385ea97/05-knowledge/results/collatz_carry_interfaces_20261004.md) suggest holding a nuisance register common rather than rechoosing it at every edge. This is an exact auxiliary clock result and not a Gilbreath leading-wall theorem or a construction of absolute shtuka.
