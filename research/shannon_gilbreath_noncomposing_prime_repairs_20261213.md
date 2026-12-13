# Two skipped-prime repairs need not compose, even under full prefix merging

Extends the [prime-3 anchor witness](https://github.com/eliottcassidy2000/abstract-structures/blob/2f2da3974109449eb024d38551b942d04a7e492a/abstract-concepts/gilbreath-prime-subsequence-merge-without-binary-apex.md). Let (P=(3,5,7,11,17,19,31,47,71,73)). Optional insertions are 37 and 59, in disjoint gaps. All four prime words have binary half-gap apices in every *proper* prefix and full terminal parity-shelf merging in every prefix. Their final apex on the insertion square is 2,1,1,2 (neither, 37, 59, both). Thus two separate repairs can undo one another, even though no earlier apex or merging alarm is raised. The final shelf is the singleton {1} in all four words; the effect is in the continuation, not the entrance.

Right-edge tapes at the final prime:

```
neither  1 11 7 5 4 3 2 2 2
37       1 11 4 1 3 0 3 1 0 1
59       1 5 5 3 1 0 2 1 0 1
both     1 5 5 4 4 4 3 3 3 2 2
```

Exact certificate (Python, uses every point of every shelf rather than an interval approximation):

```python
base = [3,5,7,11,17,19,31,47,71,73]
def audit(word):
    old = []
    apices = []
    for p,q in zip(word, word[1:]):
        g = (q-p)//2
        def fold(h):
            t = [h]
            for c in old:
                t.append(abs(t[-1]-c))
            return t
        ends = {fold(h)[-1] for h in range(g%2,g+1,2)}
        assert len(ends) == 1
        old = fold(g)
        apices.append(old[-1])
    assert all(a <= 1 for a in apices[:-1])
    return apices[-1]
assert [audit(sorted(base+e)) for e in [[],[37],[59],[37,59]]] == [2,1,1,2]
```

A repair score based only on individual optional edits cannot give the *exact* success criterion via an additive threshold. In fact the inequality for both singletons would imply the inequality for the doubleton when the empty set fails. The binary success indicator has mixed difference 0−1−1+0=−2, excluding supermodularity of that indicator. For heights the mixed difference is 2−1−1+2=2, excluding submodularity of the height function. A certificate can instead retain the joint continuation or sufficient mixed data on overlaps. This statement is about prime subsequences, not consecutive primes.