# The two old sites a sharp twelve-mark clearance must defer

The [joint versus frozen cutoffs](https://github.com/eliottcassidy2000/math/blob/04e65562417a858623d8e219083a7306ac9be3ea/research/littlewood-gilbreath-twelve-marks-frozen-versus-joint-clearance.md) are 233 and 263 for the same fixed cap-83 row. The optimal joint cutoff 233 forces **at least two** old sites to remain uncovered at 223. If exactly two old sites remain, they must be half-offsets **105 and 120**. Moreover, the last three prime buckets are then forced:

```
227 : 120,347
229 : 119,348
233 : 105,338
```

Example early assignments as (prime, half-offset representative), followed by the same three late assignments:
```
89 15
97 63
101 123
103 48
107 102
109 132
113 68
127 20
131 228
137 207
139 50
149 69
151 194
157 2
163 140
167 204
173 198
179 183
181 119
191 117
193 170
197 237
199 258
211 222
223 288
227 120
229 119
233 105
```
The sites still unresolved at 223 in this witness are 105,120,338,347,348. The 229 bucket also hits the already cleared old site 119.

## Exhaustion

At cutoff 233 the 28 usable primes must each cover exactly one of the 28 sites outside the 22-site cover D2 from the joint proof. Thus only groups meeting the outside are needed. Each candidate group covers two exact assignment columns, its prime and its unique outside site. Within this restricted system:
- If H is the proposed set of old sites missed at 223, forbid every early group touching H.
- For an old site not in H, only early groups can satisfy its coverage requirement.
- For old sites in H, only the late groups can satisfy it. The new sites can be covered at either time.

Choose an unsatisfied column of minimum remaining degree, try all its candidate groups, and delete incompatible groups by exact prime and outside-site usage. Coverage columns can be hit more than once, so only exact columns are used to delete incompatible groups. The procedure is complete by following any feasible assignment's candidate on each chosen column. Zero missed sites was excluded by the frozen cutoff. Only 25 old sites occur in any selectable late group, so checking singletons and pairs is finite. The exact sweep leaves no singleton and just one pair, and pinning the last three groups in turn leaves just the triple shown above.

Replay: run after the setup of the joint-versus-frozen note, retaining Pfull, E2, R2 and D2. This requires no external packages.

```python
from itertools import combinations, product

Q2 = [q for q in Pfull if 83<q<=233]
O = R2-D2
old = R2 & set(range(1,335))
raw = []
for q in Q2:
    for o in sorted(O):
        if any((o-e)%q==0 for e in E2):
            continue
        g = frozenset(v for v in R2 if (v-o)%q==0)
        assert g&O=={o}
        raw.append((q,o,g))
carrier = sorted(set().union(*(g&old for q,o,g in raw if q>223)))
assert len(carrier)==25

def checker(H):
    A = [(q,o,g) for q,o,g in raw if q>223 or not g&H]
    C = [{(0,q),(1,o)} |
         {(2,v) for v in g if q<=223 or v in H or v not in old}
         for q,o,g in A]
    columns = {(0,q) for q in Q2} | {(1,o) for o in O} | {(2,v) for v in R2}
    opts = {c:0 for c in columns}
    for i, S in enumerate(C):
        for c in S:
            opts[c] |= 1<<i

    def select(i, available, need):
        q,o,g = A[i]
        return available & ~(opts[(0,q)]|opts[(1,o)]), need-C[i]

    def search(available, need):
        if not need:
            return True
        bits = min((available&opts[c] for c in need),key=int.bit_count)
        while bits:
            a = bits & -bits
            bits -= a
            if search(*select(a.bit_length()-1,available,need)):
                return True
        return False

    def test(pins=()):
        available, need = (1<<len(A))-1, columns.copy()
        for i in pins:
            if not available>>i&1:
                return False
            available, need = select(i,available,need)
        return search(available,need)

    return A, test

assert not any(checker({h})[1]() for h in carrier)
hits = [p for p in combinations(carrier,2) if checker(set(p))[1]()]
assert hits == [(105,120)]
A, test = checker(set(hits[0]))
menus = [[i for i,a in enumerate(A) if a[0]==q] for q in (227,229,233)]
late = [[(A[i][0],sorted(A[i][2])) for i in J]
        for J in product(*menus)
        if set(hits[0]) <= set().union(*(A[i][2] for i in J)) and test(J)]
assert late == [[(227,[120,347]),(229,[119,348]),(233,[105,338])]]
```

This is the complementary joint route to the [frozen continuation census](https://github.com/eliottcassidy2000/math/blob/770dfd5be56dc50d313d6c9b4a18bd6dc9ce7dba/research/gilbreath-frozen-twelve-mark-exact-continuation-and-prefix-crossover.md). The [reserve ladder](https://github.com/eliottcassidy2000/math/blob/caf049637bceda8dd6e68a89c87968a99e813d8f/research/gilbreath-shift-thirty-cap83-lead-row-colored-pair-reserve.md) varies available primes; here the deadline rather than prime availability varies. All statements concern CRT divisibility, not primality.
