# Exact two-bank hybrid cap ladder for the row-238 fence

Extend [Heraclitus's five cap-677 conflict cores](https://github.com/eliottcassidy2000/math/blob/5dfd1a91dc80c1c047a83020823f0955c61fdd59/research/heraclitus-gilbreath-row238-cap677-five-hybrid-conflict-cores.md). At each paid cap below, a small flexible prime or a surviving paid prime may choose only one of its two displayed cap-683 phases. The seven existing flexible channels are treated as before: 61, 71, 809 are among the phase choices, and the four old large primes can cover one arbitrary leftover each. Keep all nine rigid phases. The minimum number of offsets left before assigning the large singletons is:

| Paid cap | Unreadable offsets | Disjoint conflict cores | Exact leftovers |
| ---: | ---: | ---: | ---: |
| 677 | 0 | 5 | 5 |
| 673 | 2 | 5 | 7 |
| 661 | 2 | 6 | 8 |
| 659 | 4 | 7 | 11 |
| 653 | 4 | 9 | 13 |
| 647 | 6 | 9 | 15 |
| 643 | 6 | 11 | 17 |
| 641 | 6 | 13 | 19 |

“Unreadable” means neither old phase at any available prime covers that offset. This differs from a conflict core: there every individual offset can be covered, but not all together. At 673 the two new losses, 1038 and 2392, are unreadable. At 661 a new three-offset conflict appears: 1066, 1752, 1786. At 641 there are thirteen disjoint conflict sets and six unreadable offsets. The same old phase choice (all second residues in Heraclitus's table) realizes every row exactly.

## Exact replay

Take `Q,U,common,options,cores` from the two-bank conflict note linked above. A single covered offset is a clause of named residue choices after applying the common classes. Dropping a prime deletes its literals, even if a different prime still sees the same offsets. Each listed conflict core is checked by exhaustive Boolean clause recursion. A failed clause set means at least one missing offset, and disjoint sets let those costs add. None of the unreadable offsets is inside a listed core. The proof uses no optimization libraries.

```python
extra = {641:[[1066,1752,1786],[102,250,2170],[18,406,630,700,808,882,928,1006,1068,1218,1552,1596,1666,1726,2406],[130,240,378,448,642,870,946,1080,1120,1200,1228,1650,1698,1822,1908,2478,3132],[1188,3456],[136,450,472,520,660,1402,1426,1492,1846,1858,1906,1926,1992,2248,2340,3288,3700,3990],[12,768,1090,1306,1446,1488,1702,1968,2070,2202,2322,2482,3760,4110],[40,58,550,1792,1912,1960,2296,2350,2676,3796,4176]],643:[[1066,1752,1786],[70,102,568,630,948,1386,1726,2406],[406,700,1006,1068,1218,1596,1666,3132],[130,378,448,520,870,1080,1120,1228,1822,1926,2340,2478,3700,3990],[450,660,1402,1492,1846,1992,3288,4110],[40,250,466,550,642,658,910,946,1188,1650,1668,1792,1806,1908,1912,2170,2350,3796,4176]],647:[[1066,1752,1786],[102,250,1006,1068,1188,1666,1912,2170,3132],[130,240,378,448,450,642,870,946,1080,1120,1200,1228,1402,1650,1698,1822,1846,1908,2478,4110],[18,40,82,376,406,550,558,660,1170,1218,1792,2350,3796,4176]],653:[[1066,1752,1786],[102,250,1006,1068,1188,1666,1912,2170,3132],[130,240,376,378,406,448,550,642,648,870,1080,1120,1170,1218,1228,1650,1822,1908,2350,2478,4176],[18,40,558,660,928,1396,3796,4188]],659:[[1066,1752,1786],[102,250,1006,1068,1188,1666,1912,2170,3132]],661:[[1066,1752,1786]],673:[],677:[]}
expected = {677:5,673:7,661:8,659:11,653:13,647:15,643:17,641:19}

def sat(clauses):
    if not clauses:
        return True
    for t in min(clauses, key=len):
        if sat([tuple(v for v in c if v != (t^1))
                for c in clauses if t not in c]):
            return True
    return False

for cap, goal in expected.items():
    live = lambda p: p <= cap or p == 809
    C = [(p,r) for p,r in common if live(p)]
    O = [(p,a,b) for p,a,b in options if live(p)]
    H = [u for u in U if not any(u%p==r for p,r in C)]
    clauses = {u:tuple(2*i+j for i,(p,a,b) in enumerate(O)
                       for j,r in enumerate((a,b)) if u%p==r) for u in H}
    missing = {u for u in H if not clauses[u]}
    K = cores + extra[cap]
    flat = sum(K, [])
    assert len(flat) == len(set(flat))
    assert set(flat) <= set(H) - missing
    assert all(not sat([clauses[u] for u in S]) for S in K)
    assert len(missing) + len(K) == goal
    chosen = C + [(p,b) for p,a,b in O]
    assert sum(not any(u%p==r for p,r in chosen) for u in U) == goal
```

The key distinction is the same as in the [observation-and-gluing atlas](https://github.com/eliottcassidy2000/abstract-structures/blob/main/cards/kaczynski-observation-gluing-atlas.md): the missing projection and the incompatible lift are different losses. The unrestricted cap-677 fence already uses outside phases, so none of this raises the unrestricted cap lower bound. And a composite fence does not establish the primality of its 240 marked offsets.

## How many outside phases are necessary?

If a core is not touched by an outside phase, all of its offset-covering choices are still from the two old banks, so at least one offset there requires a singleton. Include each unreadable offset as its own one-element core. With four large singletons, a putative fence must touch all but at most four of these disjoint cores with outside phases.

The following are exact maxima for **the mask relaxation**: permit any listed mask to join any other, even if two masks actually use the same prime. Therefore failure of this generous model is a lower bound for real outside phase choices. Success in it does not give a fence.

| Cap | Cores | Maximum touched with 0, 1, … outside phases (prefix) | Required outside phases |
| ---: | ---: | --- | ---: |
| 677 | 5 | 0, 2 | 1 |
| 673 | 7 | 0, 2, 4 | 2 |
| 661 | 8 | 0, 2, 4 | 2 |
| 659 | 11 | 0, 3, 5, 7 | 3 |
| 653 | 13 | 0, 4, 7, 9 | 3 |
| 647 | 15 | 0, 4, 7, 9, 11 | 4 |
| 643 | 17 | 0, 4, 7, 9, 11, 13 | 5 |
| 641 | 19 | 0, 4, 7, 10, 12, 14 | at least 6 |

In particular, cap 641 needs **at least six** outside phases: even five can touch only fourteen of nineteen cores. The largest individual mask touches four, so an additive count would only force four phases there. It is the shared coverage of the masks that raises the requirement.

Replay inside the cap loop above, using its local `missing,K,C,O,live` (add `maxima` from the table or compare the printed prefix):
```python
core_masks = K + [[u] for u in sorted(missing)]
old = {p: {r} for p,r in C}
old.update({p:{a,b} for p,a,b in O})
masks = set()
for p, choices in old.items():
    banned = {u%p for u in Q} | choices
    for rr in {u%p for S in core_masks for u in S} - banned:
        masks.add(sum(1<<i for i,S in enumerate(core_masks)
                     if any(u%p==rr for u in S)))
maximal = {m for m in masks if not any(n!=m and (m&n)==m for n in masks)}
states = {0}
out = []
for t in range(6):
    best = max(m.bit_count() for m in states)
    out.append(best)
    if best >= len(core_masks)-4:
        break
    states |= {a|b for a in states for b in maximal}
print(cap, out)
```
