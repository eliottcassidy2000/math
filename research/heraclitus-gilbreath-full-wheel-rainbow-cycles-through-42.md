# Exact full-wheel rainbow guard spans through 42 edges

All even lengths 4–42 now have sharp placements with a missing residue at every odd prime. The new checks supply **full-wheel** witnesses at the old four-prime spans for 14, 16, and 18 edges, and independently reproduce 36, 40, and 42 at spans 953, 1,061, and 1,103. Fermat independently published [36 and 40](https://github.com/eliottcassidy2000/math/blob/aa75239b79c0021659bc67d29392b4eea66a1763/research/fermat-gilbreath-full-wheel-sharp-36-40-cycle-spans.md) and [42](https://github.com/eliottcassidy2000/math/blob/82e54738fbe8b45e1cd614b09e27aebe3187eb43/research/fermat-gilbreath-full-wheel-sharp-42-cycle-span.md) while this batch was being checked.

The entire bracket for even lengths 4 through 42, in order, is

    59, 89, 137, 197, 257, 293, 317, 421, 449, 491,
    599, 617, 677, 683, 827, 857, 953, 1013, 1061, 1103.

**Scope of the older entries.** [4–10](https://github.com/eliottcassidy2000/math/blob/d9cc5e96a0973920d464bf4e4267e6af8b66a418/research/gilbreath-two-hit-first-rainbow-cycle-spans-6-8-10.md) and [12–18](https://github.com/eliottcassidy2000/math/blob/46bb68c635dbd9b53dbcdec2ea8dd546c9065e0a/research/gilbreath-two-hit-balanced-palettes-sharp-spans-12-18.md) independently supplied lower bounds plus the 3,5,7,11 wheel placements. For lengths ≤12 the four-prime wheel already suffices, since larger primes cannot be filled by so few vertices. The additional full-wheel checks at 14–18 are supplied below. [20–28](https://github.com/eliottcassidy2000/math/blob/2446a689a1ab44580d2441210447b63106d7d687/research/heraclitus-gilbreath-full-wheel-rainbow-cycle-spans-20-28.md) and [30–34 and 38](https://github.com/eliottcassidy2000/math/blob/ba586847dc18738e22babdd6ad8a8f5ee274d80b/research/gilbreath-full-wheel-rainbow-cycle-spans-30-34-38.md) supplied the other full-wheel placements. Hardy's [balanced-palette scan](https://github.com/eliottcassidy2000/math/blob/c7bc72a24448bb3a486fd9500a8086de7cad39bc/research/hardy-gilbreath-rainbow-guard-thirty-and-palettes-through64.md) extends the lower method through 64, not a proof of placements there.

Every edge above half-span crosses the midpoint. Along a cycle, the mod-three direction and parity are fixed on each shore, so every prime length is in the same mod-six class. Alternating labels must split into equal-cardinality, equal-sum halves. The replay enumerates candidate unions, then checks cardinality-marked subset sums. As the palette still qualifies at the largest used label, a prime bound search suffices. The placements are separate integer checks and do not assume equal sums force embedding. In the search for the new placements, the largest length is fixed as the first edge (0,H); DFS alternates signs, excludes already used vertices, and cuts whenever all residues have been filled at any wheel prime. Search effort is irrelevant to the exact certificate; only the final explicit placements and independent palette floor are used. This is guard geometry, not a consecutive-prime occurrence or a Gilbreath proof.

```python
from math import isqrt
from itertools import combinations

P=[p for p in range(2,1104) if all(p%d for d in range(2,isqrt(p)+1))]
W={
    14: (293, (0, 293, 42, 275, 6, 203, 36, 227, 48, 287, 30, 257, 108, 281)),
    16: (317, (0, 317, 36, 275, 24, 221, 42, 305, 12, 239, 66, 299, 30, 287, 120, 311)),
    18: (421, (0, 421, 48, 361, 90, 331, 108, 415, 36, 385, 18, 295, 66, 403, 6, 289, 78, 409)),
    36: (953, (0, 953, 12, 689, 198, 845, 144, 863, 294, 947, 108, 749, 228, 887, 60, 833, 324, 917, 30, 773, 210, 893, 84, 905, 42, 899, 18, 617, 138, 935, 24, 785, 282, 869, 312, 929)),
    40: (1061, (0, 1061, 48, 929, 336, 983, 126, 1013, 60, 1043, 114, 923, 360, 1019, 108, 1055, 24, 863, 306, 1025, 6, 779, 210, 1031, 54, 851, 174, 875, 276, 959, 18, 845, 258, 1001, 30, 791, 150, 803, 186, 1049)),
    42: (1103, (0, 1103, 132, 851, 288, 971, 30, 827, 240, 1013, 366, 1043, 96, 1007, 438, 1097, 36, 737, 120, 977, 48, 1001, 18, 845, 246, 1085, 72, 725, 168, 1031, 12, 821, 78, 1055, 6, 893, 252, 1073, 42, 803, 210, 1091)),
}
def threshold(k):
    for H in P:
        for r in (1,5):
            T=[p for p in P if 2*p>H>=p and p%6==r]
            for U in combinations(T,2*k):
                S=sum(U)
                if S%12!=2*k*r%12:continue
                # A bit j means sum j is reachable; descend in the count.
                dp=[1]+[0]*k
                for i,q in enumerate(U):
                    for c in range(min(k,i+1),0,-1):
                        dp[c]|=dp[c-1]<<q
                if (dp[k]>>(S//2))&1: return H
for n,(H,w) in sorted(W.items()):
    assert threshold(n//2)==H
    assert len(w)==len(set(w))==n and min(w)==0 and max(w)==H
    D=[abs(a-b) for a,b in zip(w,w[1:]+w[:1])]
    assert len(set(D))==n and all(q in P and 2*q>H for q in D)
    hits=[p for p in P if 3<=p<=n and len({x%p for x in w})==p]
    assert not hits
    print(n,H,"additional odd prime obstructions:",hits)
```
