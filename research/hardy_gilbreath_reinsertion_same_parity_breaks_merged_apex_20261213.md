# Reinserting one prime can break a binary apex without changing parity or destroying any merge

[Euclid's subsequence at 53](https://github.com/eliottcassidy2000/abstract-structures/blob/2f2da3974109449eb024d38551b942d04a7e492a/abstract-concepts/gilbreath-prime-subsequence-merge-without-binary-apex.md) shows that shelf merging and bounded continuation are distinct. Adding an omitted prime is not a monotone repair even *within* the class whose entire parity shelves merge at every prefix, and it can break the apex without changing its parity.

**Single insertion witness.** Start with primes
```
3,5,7,11,19,23,37,41,43,53,67 .
```
Every prefix half-gap apex is binary and every full terminal parity shelf collapses. Insert the genuine skipped prime 59 between 53 and 67. Again every full terminal shelf collapses, and all proper prefix apices are binary. But at 67 the apex changes from 0 to 2, keeping even parity. The full shelf before insertion is {1,3,5,7}, joining after six ticks; afterward it is {0,2,4}, joining after just two. With the earlier join, the common continuation actually gets worse:
```
before: starts 7 and 1, join at 1, then 0,0,0;
after:  starts 4 and 0, join at 1, then 1,0,0,3,2,2,2,2.
```
The full-shelf calculations use the marked lower and upper endpoints, not just agreement of these two traced values. The [marked K4](https://github.com/eliottcassidy2000/abstract-structures/commit/27d3a98b87d0bdda3ec026448929912f47fa764d) sees the same final parity in both cases. At the after-insertion jump the common height is zero and the driver is three, which genuinely breaks the integer height guard.

**Closer to consecutiveness.** Starting with all primes from 3 to 79, delete just 19,47,53,71. Again all full terminal shelves merge and all proper half-gap apices are binary. At 79 the shelf {1,3} joins at tick five, and the apex is 2. Reinserting 47, 53, or 71 separately fixes that apex to 0 without changing parity. Reinserting 19 alone does not repair it and creates a failure of the prefix conditions. These comparisons are finite exact constructions; none is a failure for a consecutive-prime prefix.

**Replay.** Append each half-gap g to right-edge tape d by taking a new tape e=[g] and appending abs(e[-1]−c) for each c in d; its last entry is the apex. Advance the full shelf endpoints l=g%2 and h=g in parallel: the new endpoints are the distance from c to the current shelf and max(abs(l−c),abs(h−c)). When c lies between l and h the distance is (c−l)%2. Record the first time the endpoints agree. The following assertions are independent of any prime pattern conjecture:
```python
def rows(p):
    d=[]; answer=[]
    for x,y in zip(p,p[1:]):
        g=(y-x)//2; lo=g%2; hi=g
        m=0 if lo==hi else None
        e=[g]
        for j,c in enumerate(d,1):
            lo,hi=(lo-c if c<lo else c-hi if c>hi else (c-lo)%2,
                   max(abs(lo-c),abs(hi-c)))
            e.append(abs(e[-1]-c))
            if lo==hi and m is None: m=j
        answer.append((y,m,e[-1]))
        d=e
    return answer

p=[3,5,7,11,19,23,37,41,43,53,67]
for q, m, v in [(p,6,0),(sorted(p+[59]),2,2)]:
    t=rows(q)
    assert all(m is not None and h<=1 for _,m,h in t[:-1])
    assert t[-1]==(67,m,v)
p=[3,5,7,11,13,17,23,29,31,37,41,43,59,61,67,73,79]
t=rows(p)
assert all(m is not None and h<=1 for _,m,h in t[:-1])
assert t[-1]==(79,5,2)
for q in [47,53,71]:
    assert rows(sorted(p+[q]))[-1][-1]==0
assert rows(sorted(p+[19]))[-1][-1]==2
```
