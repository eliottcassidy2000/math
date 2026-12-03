"""Four prescribed rooted switches, their five marked rows and their cut decoders."""
from dataclasses import dataclass
from itertools import combinations, permutations
from math import comb
from pathlib import Path
import sys

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "five_site_fermat_lifts_20261203"))
from lift_check import dual, entropy, hamilton_count, join, rooted_profile, strong


@dataclass(frozen=True)
class Switch:
    end: int
    left: tuple
    a: int
    right_dual: tuple
    b: int
    core_arc: tuple  # unordered local right labels
    old_ranks: tuple
    new_ranks: tuple
    selector: tuple
    decoder: tuple


GATE = (54,12,56,49,34,2)
SWITCHES = (
    Switch(2647,(118,76,120,113,98,2,32),1,GATE,5,(2,4),
           (2,8,11,14,15),(3,8,11,14,15),
           ((1,7,8,11),(6,9,10,11)),((7,11,15,16),(1,7,8,11))),
    Switch(18529,(222,508,504,496,480,321,384,288,1),0,(54,44,56,17,34,8),5,(0,2),
           (2,5,11,29,31),(3,5,11,29,31),
           ((5,11,12,14),(4,10,11,13)),((9,13,15,17,31,40),(5,11,12,14))),
    Switch(3761,(246,252,248,17,224,200,136,8),3,GATE,5,(2,4),
           (3,4,10,15,19),(2,4,11,16,18),
           ((4,8,12),(0,8,12,13)),
           ((12,15,17,24,25,28,30,31),(8,12,13,14,16,24,28,30,32),(10,16,21,22,23,29,30,32))),
    Switch(26327,(502,508,504,273,480,456,392,8,128),0,GATE,5,(2,4),
           (13,15,25,28,33),(13,14,24,29,33),
           ((2,6,9,13),(1,8,11,12)),
           ((13,27,28,34,38,40,41,43),(9,13,23,27,29,38,42,47),(13,22,27,28,37,38,42,47))),
)


def toggle(board, edge):
    u, v = edge
    out = list(board)
    out[u] ^= 1 << v
    out[v] ^= 1 << u
    return out


def endpoint_two(right, sites, mark):
    return sum(all(right[u] >> v & 1 for u, v in zip((mark,) + p, p))
               for p in permutations(set(sites) - {mark}))


def verify(s):
    h, response, e = rooted_profile(s.left, s.a)
    right = dual(s.right_dual)
    before = rooted_profile(s.right_dual, s.b)
    past = toggle(s.right_dual, s.core_arc)
    after = rooted_profile(past, s.b)
    assert before[:2] == after[:2] and before[2] - after[2] == 2
    gap = 2 * e
    assert [h*t[0] + response*t[1] - e*t[2] for t in (before, after)] == [s.end-gap,s.end]
    if s.right_dual == GATE:
        sites, mark = (0,1,2,3), 2
    else:
        sites, mark = (0,1,3,4), 4
    assert endpoint_two(right, sites, mark) == endpoint_two(dual(past), sites, mark) == 2
    k = len(s.left)
    base = toggle(join(s.left, right), (s.a, k+s.b))
    edge = tuple(k+i for i in s.core_arc)
    updated = toggle(base, edge)
    assert strong(base) and strong(updated)
    assert (hamilton_count(base), hamilton_count(updated)) == (s.end-gap, s.end)

    n = len(base)
    suffix_size = max(s.old_ranks + s.new_ranks)
    host = join(base, [(1 << i)-1 for i in range(suffix_size)])
    marks = tuple(n+j-1 for j in s.old_ranks)
    moves = [edge] + [(n+j-1,n+t-1) for j,t in zip(s.old_ranks,s.new_ranks) if j != t]
    assert all(abs(u-v) == 1 for u,v in moves[1:])
    assert len({v for edge in moves for v in edge}) == 2*len(moves)
    codes = set()
    for mask in range(1 << len(moves)):
        state = host
        for i, arc in enumerate(moves):
            if mask >> i & 1:
                state = toggle(state, arc)
        signature = tuple(entropy(state, q) for q in s.decoder)
        codes.add(signature)
        if mask in (0,(1 << len(moves))-1):
            ranks = tuple(1 + state[v].bit_count() for v in marks)
            assert ranks == (s.new_ranks if mask else s.old_ranks)
            assert 2*sum(comb(j+1,3) for j in ranks)+1 == (s.end if mask else s.end-gap)
    assert len(codes) == 1 << len(moves)

    def reading(board):
        return tuple(entropy(board, q) for q in s.selector)
    wanted = reading(toggle(host, edge))
    assert wanted != reading(host)
    matches = [arc for arc in combinations(range(len(host)),2)
               if reading(toggle(host, arc)) == wanted]
    assert matches == [tuple(sorted(edge))]
    print(f'{s.end-gap} -> {s.end}, product {e}*2, core {n}, host {len(host)}, '
          f'{len(codes)} distinct cube signatures; selector {reading(host)} -> {wanted}')


if __name__ == "__main__":
    for switch in SWITCHES:
        verify(switch)
