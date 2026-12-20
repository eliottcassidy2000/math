# Modulo 32, the folded tournament ledger first sees frustrated triangles

Use the [exact folded odd-cycle expansion](https://github.com/eliottcassidy2000/math/blob/d0ffbc791fac1bf2a9fcd7c999f9f0c59cce5611/research/chan-pak-folded-odd-cycle-xor-packing-and-mod-sixteen.md) for a tournament with fixed-point-free anti-involution. Retain its notation: B is the number of orbits with disjoint mates, O the number with overlapping mates, and Q the number of pairs of distinct orbits with exactly one disjointness mode. Define:
- P: pairs of single orbits with both modes;
- D: pairs of doubled orbits with all four cycles mutually disjoint;
- M: choices of one doubled and one distinct single orbit with no clash;
- U: triples of single orbits all pairwise compatible whose forced-mode constraint graph is connected and consistent.

Then
```
Ham(T) ≡ 1+4O+8(B+Q)+16(P+D+M+U)  (mod 32).
```

An accepted chart with s singles, d doubles and c connected components on the singles contributes 2^(s+2d+c). The previous mod-16 terms are retained with their integer counts. Exponent four occurs only at (s,d,c)=(2,0,2),(0,2,0),(1,1,1),(3,0,1); these are exactly P,D,M,U. Every other chart not in the mod-16 ledger is divisible by 32. For the triple test, two forced edges forming a tree automatically pass; three forced edges forming a triangle pass exactly when the crossed labels sum to zero. A triangle with odd crossed parity therefore affects this bit even if all three pairwise checks individually find a mode.

This isolates the first possible genuine consistency obstruction in the folded certificate. A shortest inconsistent cycle of length g needs at least g named single orbits. On its own connected chart the missing contribution has weight 2^(g+1); the first modulus that can detect that chart is 2^(g+2). This is a bookkeeping threshold, not a claim that each cycle length arises alone in an actual tournament. The connection to the [rooted four-vertex XOR read](https://github.com/eliottcassidy2000/math/commit/4a4913a5531c24b8aa9029a97034142a98e39cfb) is explicit: local parity becomes globally testable only after retaining the shared endpoint labels. No unrestricted Chan–Pak realization follows.