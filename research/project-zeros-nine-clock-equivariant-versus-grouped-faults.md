# A nine-clock costs nine reads, or ten if an orbit can fail together

This continues the [nine-flag Paley repair](./project-zeros-nine-flag-signed-cycle-and-puncture-law.md) and its [unrestricted fair-XOR bank](./project-zeros-nine-flag-fair-xor-two-error-frontier.md). The agreement cycle is an *actual* symmetry of this bank, not just a graph invariant. With the earlier bit numbering it sends old coordinate j to
`[0,4,8,1,5,2,3,6,9,7][j]`.
It fixes bit 0 and rotates the nine others. Bit 0 is the only puncture invariant under this cyclic action.

Require the appended bank to be invariant as a set of fair XOR functions (complements count as the same observation). The original physical bits are separate fault sites throughout. Compare independent appended faults with grouped faults where one fault can corrupt a whole selected rotation orbit. Costs count physical appended reports in either case.

At target distance 5 the exact counts are:

* Full bank: **9** appended reports, in either model.
* Delete bit 0: **9** independent reports, or **10** if appended faults hit entire orbits.

In both cases append the orbit of singleton bit 1, i.e. one copy of each cyclic coordinate. It changes at least one report on every closest full pair and at least two on every closest punctured pair. Grouped, that orbit changes only one group, so the punctured bank also needs parity of all nine cyclic bits. That parity changes precisely on pairs that disagree in the removed bit. This is a mathematical fault model for *separately failing original sensors and additional orbit blocks*; the result does not apply if a repeated physical sensor and every derived check containing its bit fail together.

Lower bounds are short. Modulo complements, represent fair masks with bit 0 zero (in the full bank add the all-coordinate parity to remove bit 0; it is constant on the states). The exact orbit inventory below has one singleton (mask 1022) and eleven nine-orbits, with no three-orbits. The singleton alone cannot close two units of distance on a punctured closest pair. In the full bank there is a distance-four pair that agrees at bit 0, so the singleton cannot separate it at all (the replay tests this). A grouped punctured closest pair needs two changed groups. Hence at least a nine-orbit and a second orbit, and the construction attains 10.

There is a sharper grouped law for every feasible target distance D>4 (namely 5 through 15): full cost 9(D−4), punctured cost 1+9(D−4). All eleven nine-orbits each hit every pair, as the finite check below verifies. The singleton adds back the removed bit. The full closest pair agreeing at bit 0 requires at least D−4 nine-orbits because the singleton is silent. Punctured the same lower bound holds, but at D−4 such orbits a closest pair that used bit 0 still needs the singleton or a further nine-orbit. Distance 15 is the ceiling in both models of grouped orbit selection: the distance-four pair agreeing at bit 0 is silent on the only singleton and there are only eleven nine-orbits.

```python
from collections import Counter
X=[570,589,185,346,182,372,744,481,976,395,812,595,661,803,103,206,902,285]
g=[0,4,8,1,5,2,3,6,9,7]
rotate=lambda a: sum(((a>>j)&1)<<g[j] for j in range(10))
sep=lambda a,x: (a&x).bit_count()%2
assert {rotate(x) for x in X}==set(X)
fair={a for a in range(2,1024,2) if sum(sep(a,x) for x in X)==9}
orbits={}
for a in sorted(fair):
    if any(a in O for O in orbits.values()): continue
    O={a}
    b=rotate(a)
    while b!=a:
        O.add(b)
        b=rotate(b)
    orbits[a]=O
assert Counter(map(len,orbits.values()))=={1:1,9:11}
assert orbits[1022]=={1022}
diff={u^v for i,u in enumerate(X) for v in X[:i]}
assert any(x.bit_count()==4 and x%2==0 for x in diff)
assert any(x.bit_count()==4 and x%2==1 for x in diff)
assert all(any(sep(a,x) for a in orbits[r])
           for r,O in orbits.items() if len(O)==9 for x in diff)
```
