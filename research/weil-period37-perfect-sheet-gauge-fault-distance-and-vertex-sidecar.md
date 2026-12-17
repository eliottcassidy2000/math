# Perfect 37-clock calibration is not fault-tolerant by itself

The [collision-free sheet gauges](https://github.com/eliottcassidy2000/math/blob/2d37a9cdbb32239a81bd40692a43c0efab63d7e8/research/heraclitus-period37-quadrilateral-sheet-gauge-location.md) recover quadrilateral location using four physically calibrated signs, but every gauge has minimum distance at most one. In the eight perfect cyclic-order gauges and the two perfect bag gauges the minimum is exactly one. Thus even one flagged sign erasure is not safe without more data.

The color report (ordered cyclic colors or unordered bag) is trusted throughout; a sign is indexed by its color on every ambiguous fiber, where the four colors are distinct. Choose a perfect gauge first. A fixed vertex bank reads one membership bit per chosen vertex. A fault can affect *any* sign or membership bit.

| Perfect frame | One flagged erasure: extra vertex reads | One wrong bit: extra vertex reads |
|---|---:|---:|
| Cyclic, six gauges in the long Frobenius orbit | 2 | 8 |
| Cyclic, the other two gauges | 3 | 8 |
| Unordered bag, either perfect gauge | 6 | 12 |

These are sharp minima **within the specified perfect-frame model**, not an optimization over nonperfect gauges paired with compensating probes, or a second physical sign frame. For example the cyclic gauge 29726 uses vertices {2,3} for the erasure; {3,6,7,11,12,13,14,15} works for one wrong bit in all eight cyclic perfect gauges. For the bag gauges, {1,6,8,10,11,14} gives distance two, and {2,3,6,7,8,9,10,11,12,13,14,15} gives distance three.

If the cycle lift type is **independently known and trusted**, all perfect gauges tolerate one erasure without any vertex bits; equal-type sign differences have even weight, and clean recovery excludes weight zero. The one-wrong-bit vertex costs then become eight cyclic and nine unordered. This result prices an independently retained mark; it does not compute a trustworthy parity from corrupted signs.

## Why distance is the exact criterion

For a two-candidate color fiber, match each sign by its distinct color. Let d_g be the Hamming distance between the calibrated sign words, and let V be the symmetric difference of their vertex sets. A bank X gives total distance d_g+|X∩V|. One erased bit demands distance at least two, and one wrong bit demands at least three. Different colors are not confused by the stated channel. Independently trusted lift type deletes only the opposite-type pairs, equivalently the odd distances.

In cyclic order the six gauges in the long orbit each have distance histogram (0,12,243,24,9), and the other two each have (0,18,243,18,9), indexed by distances 0 through 4. For the two unordered perfect gauges the histogram is (0,90,333,54,9). Keeping all fibers (including opposite lift type), exhausting all 2^17 gauges gives minimum distance zero or one only: the counts of gauges at distance one are 8 and 2 in the two modes, agreeing with the independently obtained perfect-mask list. The closest pairs for the observer are not the equal-type pairs alone.

## Exact replay

Generate all fibers D[key(w,ordered)] as in the [base gauge replay](https://github.com/eliottcassidy2000/math/blob/2d37a9cdbb32239a81bd40692a43c0efab63d7e8/research/heraclitus-period37-quadrilateral-sheet-gauge-location.md), where each member is (vertex tuple, color-to-(endpoint mask, sign) map, parity). In place of its same-type filter, run this for each mode:

```python
rows=[]
for F in D.values():
    if len(F)==1: continue
    (v,A,p),(w,B,q)=F
    rows.append((mask(v)^mask(w),
                 [(m^B[k][0],s^B[k][1]) for k,(m,s) in sorted(A.items())]))
assert len(rows)==(288 if ordered else 486)

def distances(g):
    return [(V,sum(((a&g).bit_count()&1)^b for a,b in pairs))
            for V,pairs in rows]

def optimum(L,target,same_only=False):
    need={}
    for V,d in L:
        if d>=target or (same_only and d%2): continue
        need[V]=max(need.get(V,0),target-d)
    constraints=sorted(need.items(),key=lambda x:-x[1])
    for size in range(19):
        opts=[mask(S) for S in combinations(range(1,19),size)
              if all((mask(S)&V).bit_count()>=h for V,h in constraints)]
        if opts:return size,len(opts),min(opts)

long_orbit={29726,56307,70333,70896,105916,113489}
short_orbit={70844,105457}
for g in (long_orbit|short_orbit if ordered else short_orbit):
    L=distances(g)
    hist=tuple(sum(d==j for V,d in L) for j in range(5))
    expect=(0,12,243,24,9) if g in long_orbit else (0,18,243,18,9)
    assert hist==(expect if ordered else (0,90,333,54,9))
    results=[optimum(L,2),optimum(L,3),optimum(L,3,True)]
    wanted=[(2,3),(8,18),(8,18)] if g in long_orbit else [(3,18),(8,18),(8,18)]
    assert [r[:2] for r in results]==(wanted if ordered else [(6,3),(12,135),(9,54)])
```

The all-gauge distance check can instead be appended to the original C++ loop, passing these same rows without its p!=q filter: for each g take the least of the sums of ((parity(g&m)) XOR y) over the four pairs in any row; verify histogram (131064,8,0,0,0) for cyclic and (131070,2,0,0,0) for bags.

The [rooted tournament fourth-trace cut code](https://github.com/eliottcassidy2000/math/blob/4a4913a5531c24b8aa9029a97034142a98e39cfb/05-knowledge/results/kaczynski_rooted_fourth_trace_cut_code_20261212.md) motivates pricing the extra cut bits; the [Frobenius action on perfect gauges](https://github.com/eliottcassidy2000/math/blob/f8b687fee1c2a6eb9227db07d3303b773c71391e/research/heraclitus-period37-quadrilateral-sheet-gauge-location.md#frobenius-exchanges-the-two-perfect-bag-gauges) divides the cyclic calibration space into short and long orbits; the [shared-clock duplicated CRT cell](https://github.com/eliottcassidy2000/absolute-shtuka/blob/8004c664beda17b57cb002ad968cc43406d32099/sources/weil-project03-two-erasure-adjacent-rank-sharp-height.md) suggests pricing what is actually read after a fault rather than clean injectivity alone. All results here concern the auxiliary period-37 carrier, not a prime-gap or leading-column theorem.
