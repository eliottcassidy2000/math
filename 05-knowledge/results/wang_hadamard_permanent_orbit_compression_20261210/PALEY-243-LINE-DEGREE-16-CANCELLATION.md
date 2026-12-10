# Degree 16 also cancels in the order-244 fifth digit

The Paley order-244 line quotient has C₁₆=[z¹⁶]per(I+zB)≡0 mod 243. With the [earlier ledger](PALEY-243-LINE-DEGREE-14-AND-WEIGHTED-DEGREE.md), **only C₁₈ and C₂₀ remain** for its fifth defining-prime digit. The digit and Wang's conjecture remain open.

For degree 16, the [rooted denominator](PALEY-243-LINE-ROOTED-GRAPH-REDUCTION.md) is L=10321920 with v₃(L)=2, so it suffices to compute F₁₆ modulo 27. The [connected-log identity](PALEY-243-CONNECTED-LOG-REDUCTION.md) also allows connected input data only; here disconnected raw terms already have an extra 81 and are individually zero at the working precision.

## Two lossless pruning rules

* A singleton of the label partition gives a degree-two graph vertex. Two such vertices sharing an edge give zero: contracting one makes the other degree one, or their double edge was a disconnected two-vertex component. Otherwise each original singleton can be removed at cost a factor 3. So a partition with initial weight of valuation v contributes nothing modulo 27 if it has more than 2−v singleton blocks. In a partial partition that number can still decrease by at most the number of unassigned labels. Also at most 2−v vertices can be removed by any sequence of nonzero degree-two contractions, whether or not the vertices were original singletons.
* A connected terminal graph with minimum degree four has at most eight vertices in degree 16. For eight vertices the [weighted kernel bound](PALEY-243-LINE-DEGREE-14-AND-WEIGHTED-DEGREE.md) kills the rooted sum modulo 27, because 3·16<8(8−1)−2(3−1). Hence we can cap terminal vertex count at seven. If a completed partition has eight nonsingleton blocks, it must consist entirely of eight pairs, which is exactly this dead case.

Both prunings use the valuation of the *weighted* cycle-profile coefficient, including L/z_λ. Early cuts cannot remove a case later rescued by a lower 3-adic valuation, as Möbius factors and contractions can only add valuation.

## Complete replay result

The [integer compiler](paley-rooted-degree16.cpp) enumerates the 22 even cycle profiles in lexicographic nondecreasing-part order. Each was replayed separately at degree 16 modulo 27, with no timeout or failed profile. Their individual numbers of nonzero canonical keys were

    42,267,422,645,737,859,884,713,0,727,813,
    818,787,852,804,468,787,825,812,875,804,680.

That is 14,621 profile-key entries over 1,266 distinct labeled-orientation keys after canonicalization. **Every aggregate key has weight zero modulo 27.** Thus no terminal graph homomorphism sums need evaluation.

Compile with C++20, then run `./a.out 16 i` for every integer i from 0 to 21 (or omit i to run all profiles in one invocation and combine internally). Each line of stdout contains the terminal vertex count, a canonical upper-triangular multiplicity string and the weight modulo 27. Exact combination is just:

```python
from collections import defaultdict
from pathlib import Path
total = defaultdict(int)
for i in range(22):
    # Each file came from a successful exit of ./a.out 16 i.
    for line in Path(f"{i}.txt").read_text().splitlines():
        n, key, weight = line.split()
        total[n, key] = (total[n, key] + int(weight)) % 27
assert len(total) == 1266
assert all(x == 0 for x in total.values())
```

The [separate-factor discussion](https://app.slack.com/archives/C0CR5PHT4LR/p1796899464213079) suggested splitting all profiles for replay while preserving their exact shared keys. No individual profile's partial ledger can be used as the aggregate. The two remaining profiles of degrees, 18 and 20, need modulus 243 and stronger pruning to finish.
