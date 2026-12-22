# Exact bounded raw cap at coarse alphabet 0–12

Let (D) take the absolute differences of adjacent entries. Let F(B) be the least C such that every word (q_0,ldots,q_{m-1}) over integers 0 through B has a raw tape in 0 through C with second difference row (q_0,q_0,ldots,q_{m-2},q_{m-2},q_{m-1}).

**Result: F(12)=22.** This concerns integer tapes, not consecutive-prime realizability.

For the upper bound use [the fixed-distance odd-factor construction](https://github.com/eliottcassidy2000/math/blob/b0268fb8a04675acb580e9ba8dc36cdf4e3b7f09/research/hadamard-gilbreath-nonbinary-zoom-odd-factor-universal-carrier.md) with the prime 3 dividing 12. The pairs have distance 12 and lower endpoint x in 0 through 10. The signed walk takes x to x±q modulo 12, with wraps encoded by the pair orientation. Start with x+1 nonzero modulo 3 and each step has at least one sign preserving this, which avoids the forbidden x=11.

For the lower bound, take the 59-symbol word obtained by putting 12 before, between and after the following symbols:

    6 6 6 9 7 8 7 7 10 7 10 7 10 7 8 8 4 4 4 4 4 8 6 9 6 10 6 9 6

Here is a literal replay with every ordered pair, no reflection quotient or pruning. For each symbol it checks one copy (endpoints b,c) and then the second (next ordered pair c,d). The final read only needs one copy.

```python
middle = [6,6,6,9,7,8,7,7,10,7,10,7,10,7,8,8,4,4,4,4,4,8,6,9,6,10,6,9,6]
word = [12] + [v for q in middle for v in (q,12)]

def replay(cap):
    heights = range(cap+1)
    pairs = {(a,b) for a in heights for b in heights}
    counts = []
    for q in word:
        mid = {(b,c) for a,b in pairs for c in heights
               if abs(abs(a-b)-abs(b-c)) == q}
        pairs = {(c,d) for b,c in mid for d in heights
                 if abs(abs(b-c)-abs(c-d)) == q}
        counts.append((len(mid),len(pairs)))
    return counts

lo, hi = replay(21), replay(22)
assert len(word) == 59
assert lo[-4:] == [(22,12),(8,8),(4,2),(0,0)]
assert hi[-1] == (162,174)
```

At cap 21 even the last *single* 12 cannot be read. Monotonicity excludes every smaller cap. This certificate does not claim the word is shortest.
