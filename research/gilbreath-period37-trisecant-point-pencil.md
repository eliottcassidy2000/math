# The 37-clock: a point-pencil census of trisecants

The [seven trisecant orbits](https://github.com/eliottcassidy2000/math/blob/968e176fae6b124b970adae60b651a6bb29de5f8/research/gilbreath-period37-exact-cross-direction-secants-and-seven-trisecant-orbits.md) describe individual lines. Here is a second incidence invariant: how those lines cluster inside a hyperplane through the entire occupied direction of a marked point. Fix that point at [1] and its direction at K. There are 171 hyperplanes through K containing 207 marks; these and only these contain cross-direction trisecants through [1].

Of these 171 hyperplanes, **26 contain zero** such trisecants, **36 contain two**, **54 contain four**, **54 contain six**, and **one contains eighteen**. The last one is the relative-trace plane with target J-line J itself. Its eighteen pairs of other directions are exactly the antipodes (i,−i) modulo 37. The result holds at every marked point by multiplication.

## Formula

Write t_i=Tr_(F/K)(ζ^i), and use the field notation of the linked paper. For 1≤i<j≤36 there is exactly one cross-direction trisecant at [1] with the other two directions i,j. Its vector generators are 1 and (t_j/t_(i−j))ζ^i. Under Tr_(F/K) these generators become 0 and t_i t_j/t_(i−j). So the unique hyperplane containing this trisecant and K is characterized by the quotient class
```
v(i,j) = (t_(i−j)/(t_i t_j))^511.
```
The inverse is just a labeling convention and 511 kills exactly J*. All t_i (i≠0) lie in C by the trace identity, so the label lies in the cyclic 171-element group C/J*. In particular the pencil has 171 planes that can carry these lines. The other 342 planes through K meet the marked set only along K. When j=−i, t_j=t_i and t_(2i)=t_i², so the label is 1. The computation below shows the eighteen antipodal pairs exhaust that label.

The invariant is stronger than the total: all 171 planes have identical 207-point intersections but very different marked incidence at [1]. For each label, pairs within a plane are disjoint in their directions. Otherwise two trisecants through [1] would share the same marked point in an outside direction, since a plane through K meets each other K-direction in just one J-point. The resulting lines would coincide, contradicting the cross-direction cap of three.

## Replay

Append this after the field setup of the [original 37-clock replay](https://github.com/eliottcassidy2000/math/blob/35dc82992bdc584e1b274030b123fc946877355f/research/gilbreath-prime-37-sharp-nine-parity-bits-via-missing-cubic-coset.md):
```python
from collections import Counter
t = [Pw(z,i)[1] for i in range(37)]
pairs = {}
for i in range(1,37):
    for j in range(i+1,37):
        denom = m(t[i],t[j])
        x = m(t[j-i],Pw((denom,0),q-2)[0])
        label = Pw((x,0),511)[0]
        pairs.setdefault(label,[]).append((i,j))
g = Pw((2,0),3*511)[0]
labels = {Pw((g,0),i)[0] for i in range(171)}
assert len(labels)==171 and pairs.keys() <= labels
counts = Counter(len(pairs.get(x,())) for x in labels)
assert counts == {0:26,2:36,4:54,6:54,18:1}
assert pairs[1] == [(i,37-i) for i in range(1,19)]
for cell in pairs.values():
    assert len({x for pair in cell for x in pair}) == 2*len(cell)
seen=set()
orbit_counts=Counter()
for x in labels:
    if x in seen: continue
    y=x; k=0
    while y not in seen:
        seen.add(y); k+=1
        assert len(pairs.get(y,())) == len(pairs.get(x,()))
        y=m(y,y)
    orbit_counts[len(pairs.get(x,())),k]+=1
assert orbit_counts == {(18,1):1,(6,18):3,(2,18):2,(4,18):3,
                        (0,18):1,(0,6):1,(0,2):1}
```

This is a local incidence law in the auxiliary parity register, not a bound on prime-gap heights.
