"""Pack Frobenius-stable polar blocks and mirror triples in the actual upper field."""

from collections import Counter
from functools import reduce
from operator import xor

from polar_lifts import orbit, power


def solve(q, polynomial):
    N = q*q+1
    upper = orbit(2,N,polynomial)
    exponent = {unit:j for j,unit in enumerate(upper)}
    square = {unit:upper[2*j%N] for j,unit in enumerate(upper)}
    pairs = {upper[j]^upper[-j]:(upper[j],upper[-j]) for j in range(1,(N+1)//2)}
    for seed in range(2,q**4):
        g = power(seed,(q**4-1)//(q+1),polynomial)
        if g != 1:
            break
    lower = orbit(g,q+1,polynomial)
    for j,x in enumerate(lower):
        square[x] = lower[2*j%(q+1)]
    for trace,(a,b) in pairs.items():
        square[trace] = square[a]^square[b]

    def conjugates(x):
        values = [x]
        y = square[x]
        while y != x:
            values.append(y)
            y = square[y]
        return values

    equivariant = {1:(1,)}
    equivariant.update((x,pairs[x]) for x in lower if x in pairs)
    used = {y for block in equivariant.values() for y in block}
    shortest = dict(equivariant)
    missing = sorted({min(conjugates(x)) for x in lower if x not in equivariant})
    trace_used = {x for x in lower if x in pairs}
    traces = sorted(pairs)
    for x in missing:
        for a in traces:
            b = x^a
            if b not in pairs or a in trace_used or b in trace_used:
                continue
            oa,ob = conjugates(a),conjugates(b)
            if b not in oa:
                break
        else:
            raise AssertionError("no conjugate inverse-pair packing")
        trace_used.update(oa+ob)
        for z,s,t in zip(conjugates(x),oa,ob,strict=True):
            block = (*pairs[s],*pairs[t])
            assert used.isdisjoint(block)
            used.update(block)
            equivariant[z] = block

    # Reserve quadruples too, so the two disjoint packings can be mixed by orbit.
    reserved = set(used)
    for x in missing:
        free = [v for v in upper if v not in reserved]
        free_set = set(free)
        for i,a in enumerate(free):
            a_orbit = set(conjugates(a))
            for b in free[i+1:]:
                c = x^a^b
                if c not in free_set or b in a_orbit or c in a_orbit or c in conjugates(b):
                    continue
                break
            else:
                continue
            break
        else:
            raise AssertionError("no disjoint mirror triple")
        lower_orbit = conjugates(x)
        oa,ob,oc = map(conjugates,(a,b,c))
        assert len(oa) == 2*len(lower_orbit)
        for j,(u,v,w) in enumerate(zip(oa,ob,oc,strict=True)):
            z = lower_orbit[j%len(lower_orbit)]
            assert u^v^w == z and reserved.isdisjoint((u,v,w))
            reserved.update((u,v,w))
            if j < len(lower_orbit):
                shortest[z] = (u,v,w)

    def costs(blocks):
        values = [v for z,block in blocks.items() for v in block]
        assert len(set(values)) == len(values) and set(values) <= exponent.keys()
        assert all(reduce(xor,blocks[z]) == z for z in lower)
        return Counter(map(len,blocks.values())),len(values)

    def defects(blocks,step):
        def act(x):
            for _ in range(step):
                x = square[x]
            return x
        return sum({act(u) for u in block} != set(blocks[act(z)]) for z,block in blocks.items())

    ec,etotal = costs(equivariant)
    sc,stotal = costs(shortest)
    assert defects(equivariant,1) == 0
    bad = [defects(shortest,k) for k in (1,2,4,8,16)]
    if q == 4:
        assert ec == sc == {1:1,2:4} and etotal == stotal == 9 and bad == [0]*5
    if q == 2:
        assert ec == sc == {1:1,2:2} and etotal == stotal == 5 and bad == [0]*5
    if q == 16:
        assert (etotal,stotal) == (49,41) and bad == [1,2,4,8,0]
    if q == 256:
        assert ec == {1:1,2:144,4:112} and etotal == 737
        assert sc == {1:1,2:144,3:112} and stotal == 625
        assert bad == [7,14,28,56,112]
        for budget in (0,10,11,15,16,37,111,112):
            whole,rem = divmod(budget,16)
            mix = dict(shortest)
            for i,x in enumerate(missing):
                if i < whole:
                    count = 16
                elif i == whole and 3*rem > 32:
                    count = rem
                else:
                    break
                for z in conjugates(x)[:count]:
                    mix[z] = equivariant[z]
            assert costs(mix)[1] <= 625+budget
            total_bad = sum(defects(mix,k) for k in range(32))
            assert total_bad == 32*(56-8*whole)-max(0,3*rem*rem-32*rem)
    print(f"q={q} symmetric={etotal} shortest={stotal} shortest defects at powers 1,2,4,8,16: {bad}")


if __name__ == "__main__":
    solve(2,0x1f)
    solve(4,0x139)
    solve(16,0x1e38f)
    solve(256,0x100210801)
