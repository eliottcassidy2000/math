"""Direct permutation control for reducible neutral donors. Requires nauty's gentourng."""
from functools import cache
from itertools import combinations, permutations
import subprocess


@cache
def positions(n):
    return {edge: i for i, edge in enumerate(combinations(range(n), 2))}


@cache
def permutations_with_steps(n):
    step = positions(n)
    answer = []
    for word in permutations(range(n)):
        backward = forward = 0
        for u, v in zip(word, word[1:]):
            if u < v:
                forward |= 1 << step[u,v]
            else:
                backward |= 1 << step[v,u]
        answer.append((word[0], word[-1], forward, backward))
    return answer


@cache
def profile(n, mask):
    if n == 0:
        return 1, (), ()
    h, ends, split = 0, [0]*n, [0]*n
    for first, last, forward, backward in permutations_with_steps(n):
        errors = ((mask & forward) | (~mask & backward)).bit_count()
        if errors == 0:
            h += 1
            ends[last] += 1
            split[first] += n
        elif errors == 1:
            split[first] += 1
    return h, ends, split


def induced(n, mask, subset):
    return sum(((mask >> positions(n)[edge]) & 1) << k
               for k, edge in enumerate(combinations(subset,2)))


def last_component(n, mask):
    reach = [{i} for i in range(n)]
    for (u,v), k in positions(n).items():
        if (mask >> k) & 1:
            u,v = v,u
        reach[u].add(v)
    for v in range(n):
        for s in reach:
            if v in s:
                s.update(reach[v])
    return sorted(set.intersection(*reach))


def check():
    boards = marks = reversals = drops = 0
    for n in range(2,8):
        stream = subprocess.check_output(['gentourng','-q',str(n)],text=True).splitlines()
        for word in stream:
            mask = sum((bit == '0') << i for i,bit in enumerate(word))
            core = last_component(n,mask)
            if len(core) == n:
                continue
            boards += 1
            prefix = sorted(set(range(n)) - set(core))
            factor = profile(len(prefix),induced(n,mask,prefix))[0]
            sub = induced(n,mask,core)
            a, e, b = profile(n,mask)
            aa, ee, bb = profile(len(core),sub)
            assert a == factor*aa
            for v in range(n):
                if e[v] == 0:
                    continue
                assert v in core
                marks += 1
                u = core.index(v)
                assert (e[v],b[v]) == (factor*ee[u],factor*bb[u])
                for edge,k in positions(n).items():
                    reversals += 1
                    changed = mask ^ (1<<k)
                    anew, enew, bnew = profile(n,changed)
                    if (anew,bnew[v]) != (a,b[v]) or enew[v] >= e[v]:
                        continue
                    drops += 1
                    assert set(edge) <= set(core) and last_component(n,changed) == core
                    subnew = induced(n,changed,core)
                    ac,ec,bc = profile(len(core),subnew)
                    assert (ac,bc[u]) == (aa,bb[u])
                    assert factor*(ee[u]-ec[u]) == e[v]-enew[v]
    print('Reducible classes, positive ending marks, marked flips, genuine drops:',boards,marks,reversals,drops)
    assert (boards,marks,reversals,drops) == (135,386,7560,6)


if __name__ == '__main__':
    check()
