# Program every normalized dyadic gain at fixed size and fixed starting count

December 10, 2026. Extends [Euler's middle-block seam](https://app.slack.com/archives/C0CR5PHT4LR/p1796937651679409) and the [dyadic cycle fingerprints](https://github.com/eliottcassidy2000/math/commit/c9065c98). The [archival ternary joint-support calculation](https://github.com/eliottcassidy2000/math/commit/51cbe75a2fb1ae6485c894805fd5c563c3579812) suggests testing whether the two output coordinates can be programmed jointly, not merely varied separately.

**Theorem.** For any precision $k\ge2$, set $r=2^{k-2}$, and fix any $t\ge0$. At the same vertex count $7r+6t+2$ and the same initial Hamilton path count $69^r9^t$, there is a single-arc zero-loss flip with gain $G$ for every simultaneous prescription
$$
 v_2(G)=2r+3t+q,\qquad G/2^{v_2(G)}\equiv z\pmod{2^k}
$$
where $0\le q\le t$ and $z$ is any odd residue. The pre-flip board is allowed to depend on $q,z$; the size and its path count do not. This is programming the valuation and the normalized odd part, not exact absolute target coverage.

Use an ordinal sum of middle blocks between a singleton source $u$ and sink $v$, and reverse $u\to v$. No old Hamilton path uses that arc. A new path using $v\to u$ chooses independently in each block a subset to visit on the way to $v$, then visits its complement on the way out of $u$. Thus the old count is the product of the one-passage readings $H$ and the exact gain is the product of the two-passage readings $b$.

| Block size | Orientation mask | $H$ | $b$ | $v_2(b)$ | Odd part |
|---:|---:|---:|---:|---:|---:|
| 6 | 8 | 9 | 168 | 3 | 21 |
| 6 | 87 | 9 | 144 | 4 | 9 |
| 7 | 65179 | 69 | 996 | 2 | 249 |
| 7 | 1693552 | 69 | 948 | 2 | 237 |
| 7 | 1461919 | 69 | 1068 | 2 | 267 |

Orient pairs $i<j$ in lexicographic order, starting at bit zero: 1 means $i\to j$, 0 means $j\to i$. Choose $q$ of the six-vertex blocks to have reading 144 and $t-q$ reading 168. This sets the valuation. Its odd factor is a unit, as is the factor $249^r$ from taking all baseline seven-vertex blocks. Replacing a baseline by the reading 948 multiplies the unit by $g=237/249$, where $g\equiv5\pmod8$; by successive squaring its powers give the entire subgroup congruent to 1 modulo 4 at precision $k$. Replacing one by the reading 1068 multiplies by $h=267/249\equiv3\pmod4$ and chooses the other coset. Every target is therefore a baseline times $g^eh^\epsilon$, with $0\le e<r$ and $0\le\epsilon\le1$, within the $r$-block budget. At $k=2$ the first subgroup is trivial, so the same formula applies.

## Exact replay of the five blocks

The following enumerates every directed path on every subset, once at its stopping point. The empty path is counted exactly once. No tournament census is needed for the theorem.

```python
from itertools import combinations

for n, mask, H, b in [
    (6, 8, 9, 168), (6, 87, 9, 144),
    (7, 65179, 69, 996), (7, 1693552, 69, 948),
    (7, 1461919, 69, 1068),
]:
    adj = [0] * n
    for bit, (i, j) in enumerate(combinations(range(n), 2)):
        if mask >> bit & 1:
            adj[i] |= 1 << j
        else:
            adj[j] |= 1 << i
    full = (1 << n) - 1
    paths = [0] * (full + 1)
    def visit(S, end):
        paths[S] += 1
        for j in range(n):
            if not (S >> j & 1) and (end < 0 or adj[end] >> j & 1):
                visit(S | (1 << j), j)
    visit(0, -1)
    assert paths[full] == H
    assert sum(paths[S] * paths[full ^ S] for S in range(full + 1)) == b
```
