# One reversible comparison supports a full four-level binary path-count tree

December 10, 2026. A six-vertex tournament with 33 spanning paths supports **all four levels** of the rule `H → 2H−1 or 2H+1` when a child may add one vertex and reverse at most one previously present arc. The 16 leaves are the odd integers from 513 to 543. The first two edges at the root are genuine induced extensions; from the 67-path child, the same old arc reversal supports **both** mixed continuations 133 and 135 under different attachments. It is deliberately not a claim about induced one-vertex children without rewiring or about arbitrary-depth recursions.

This uses [the arbitrary-attachment scan](https://app.slack.com/archives/C0CR5PHT4LR/p1796897241365589) to locate candidates. A seeded scan of 12,000 boards at orders 9, 10, 11 found no complete depth-two tree using induced additions alone. Greedy rewiring then gives depth four only after retuning the representatives of 267 and 271: retaining the first representative of a count is not closed under the recursion. The certificate below is independent of the candidate scan and checks all 31 boards with elementary direct subset DP. 20 of its 30 moves use a rewire.

## Exact certificate and independent replay (Python 3)

In the row masks, bit j of row i records the arc from i to j. A child mask has bit (i) set if the old vertex (i) beats the new last vertex. Pair entries in the table are the minus child and then the plus child, and each entry is [mask, optional pair of old endpoints to flip]. All indices are zero-based.

```python
root = [14,60,24,48,33,5]
moves = {
    33: [[1,None],[31,None]],
    65: [[1,None],[66,None]],
    67: [[107,[0,1]],[75,[0,1]]],
    129: [[1,None],[239,None]],
    131: [[239,None],[215,[0,1]]],
    133: [[251,[0,3]],[159,[2,3]]],
    135: [[223,None],[155,[2,3]]],
    257: [[1,None],[495,None]],
    259: [[3,[4,8]],[242,[0,7]]],
    261: [[193,[0,5]],[198,[0,1]]],
    263: [[88,[0,6]],[128,[1,6]]],
    265: [[32,[2,3]],[286,[2,3]]],
    267: [[347,[0,3]],[382,[0,3]]],
    269: [[123,[0,5]],[82,[5,8]]],
    271: [[223,[2,4]],[17,[0,5]]],
}

def check_tournament(e):
    n = len(e)
    assert all(0 <= row < (1 << n) for row in e)
    assert all(not (e[i] >> i & 1) for i in range(n))
    assert all(((e[i] >> j) ^ (e[j] >> i)) & 1
               for i in range(n) for j in range(i+1, n))

def hamilton(e):
    check_tournament(e)
    n = len(e)
    full = (1 << n)-1
    dp = [[0]*n for _ in range(1 << n)]
    for i in range(n):
        dp[1 << i][i] = 1
    for S in range(1, full+1):
        for i in range(n):
            if not dp[S][i]:
                continue
            choices = e[i] & (full ^ S)
            while choices:
                bit = choices & -choices
                choices ^= bit
                j = bit.bit_length()-1
                dp[S|bit][j] += dp[S][i]
    return sum(dp[full])

def child(e, mask, flip):
    e = e.copy()
    n = len(e)
    assert 0 <= mask < (1 << n)
    if flip is not None:
        a, b = flip
        assert 0 <= a < b < n
        e[a] ^= 1 << b
        e[b] ^= 1 << a
    for i in range(n):
        e[i] |= (mask >> i & 1) << n
    e.append(((1 << n)-1) ^ mask)
    return e

levels = [[(33,root)]]
for depth in range(4):
    levels.append([(2*h+sign, child(g,*move))
                   for h,g in levels[-1]
                   for sign,move in zip((-1,+1),moves[h])])
for depth, level in enumerate(levels):
    assert len(level) == (1 << depth)
    for h,g in level:
        assert hamilton(g) == h
assert [h for h,g in levels[-1]] == list(range(513,544,2))
```

The point of changing one old comparison is not just to reach an isolated count. The same changed seam supplies both children of the 67 board, while a different representation at the next level keeps both further descendants available. This does not yet give a generating invariant or a covering proof above any bound.
