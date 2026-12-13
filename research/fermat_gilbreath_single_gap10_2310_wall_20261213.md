# A single gap-10 seed cannot hold height three past cut 13 on the 2310 wheel

2026-12-13. This sharpens [Shannon's perpetual mod-30 splice](https://github.com/eliottcassidy2000/math/commit/d066f60eff67d9a668ddac78a58184ea063b2dca) by classifying **all** finite words in its first-gap regime, not merely testing periodic continuations. The starting mechanism is the [curried marked unit wall](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/triangular-seed-curried-fold-and-gilbreath-unit-wall.md). The new move is to invert the boundary time history before putting the wheel on it.

Write D for adjacent absolute differences. Let g have L normalized gap entries, raw gaps 2(g_i+1), g_0=4 and 0<=g_i<=3 for i>0. Label the cuts on g itself, not on the original prime row: for t>=1 the original row at depth t+1 is twice D^t g. A prefix is a mod-P unit tape if some translate of its cumulative raw offsets lies entirely in the units modulo P.

**Theorem.** If (D^t g)_0=3 for every 2<=t<=L-1, then L<=14 modulo 210, and L<=13 modulo 2310. These lengths are sharp. The two extremal words modulo 2310 are
`(4,0,1,2,3,2,1,0,1,2,3,2,1)` and `(4,0,1,2,3,2,1,2,3,2,1,0,1)`.
Thus no tape with this first-gap rule and prime labels all above 11 can hold height 3 on every normalized cut 2 through 13. Cut 12 is the last possible one in this **uninterrupted** run. Resurrections after a lower apex are not ruled out.

## Invert the boundary

For every t, entries of D^t g at sites i>=1 lie in [0,3] by the maximum principle on the right-hand subcone. If the apex is 3 at consecutive cuts t,t+1, its neighbor at t must consequently be zero: |3-y|=3 allows only 0 in [0,3]. So the first entries of the rows of D^2(g[1:]) vanish at cuts 0 through L-4. For any nonnegative sequence u, (D^j u)_0=0 for 0<=j<k iff its first k entries vanish: if the first j entries vanish, then (D^j u)_0=u_j. Therefore D^2g=(3,0,...,0). The reverse follows by subtracting an adjacent zero repeatedly. Equivalently, a height-three run is a time-two impulse on the whole tested cone.

It follows that |g_(i+1)-g_i| is constant c for i>=1. The first apex is ||4-g_1|-c|=3. With g_1 and its neighbor in [0,3], the only possible cases are (g_1,c)=(1,0) or (0,1). The former has first raw offsets 0,10,14, covering all classes mod 3. The latter starts at (4,0) and the rest is an arbitrary nearest-neighbor walk on {0,1,2,3}, before wheel checks.

## Exact prefix replay

For a squarefree product P, some translate is a unit tape iff the offset set misses a residue modulo every prime dividing P. Necessity is immediate; CRT selects the simultaneous starting residue for sufficiency. Failed offset sets cannot revive under extension. The following finite recursion lists distinct gap words, not translates:

```python
def words(ps, stop):
    W = [((4, 0), (0, 10, 12))]
    history = {}
    for L in range(2, stop + 1):
        history[L] = W
        W = [(g+(z,), S+(v,))
             for g, S in W for z in range(4)
             if abs(z-g[-1]) == 1
             for v in [S[-1]+2*(z+1)]
             if all(len({a % p for a in S+(v,)}) < p for p in ps)]
    return history
A = words((3,5,7), 15)
B = words((3,5,7,11), 14)
assert [len(v) for v in A.values()] == [1,1,2,2,2,2,3,3,3,3,4,3,3,0]
assert [len(v) for v in B.values()] == [1,1,2,2,2,2,3,3,3,3,4,2,0]
assert [s for g,s in B[13]] == [
    (0,10,12,16,22,30,36,40,42,46,52,60,66,70),
    (0,10,12,16,22,30,36,40,46,54,60,64,66,70)]
assert all(len({v%p for v in s})<p
           for _,s in B[13] for p in (2,3,5,7,11,13))
```

Both last words are globally admissible, since each has just 14 offsets. Conditional on [Dickson](https://conjectures.io/problems/dickson-dickson-conjecture), each occurs infinitely often among consecutive primes: for each missing interior offset b choose a distinct auxiliary prime q_b>70, and use CRT to fix the translate to -b modulo q_b. None of the retained offsets is blocked there; at primes not dividing the progression step, admissibility is unchanged. The extra primes force the unwanted offsets composite for sufficiently large translates.

For a smaller **unconditional** prime instance, the consecutive primes from 348421 to 348463 have normalized word (4,0,1,2,3,2,1,0). Trial division through 590 certifies every label and every intervening composite (the complete prime list in that interval is 348421, 348431, 348433, 348437, 348443, 348451, 348457, 348461, 348463). This gives the height-three run on cuts 2 through 7.

## What transfers

On the inverted tail, the signed gap comparisons telescope: each transition is +1 or -1 and the excess of rises over falls equals g_(L-1)-g_1, in absolute value at most 3 even for any subsegment. This supplies one exactly controlled block type for [Erdős #218, preceding larger-or-equal gap variant](https://conjectures.io/problems/erdos218-erdos-218-variants-ge?mode=counterexample). Outside this tail the magnitudes differ and ties are possible; the telescoping weighted sum provides no bound for the unweighted density in that problem.

Likewise, killing this uninterrupted front is not control of arbitrary sparse violations. A single seed can still have other histories, and the sharp words do not carry any density guarantee. The next structural test is an inverse description allowing a bounded number of lower-apex cuts instead of assuming height three at every cut.
