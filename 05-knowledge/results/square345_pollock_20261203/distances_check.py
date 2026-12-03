"""Check square-sum distance and cycle readings directly on the labelled vertices."""
from collections import deque
from itertools import combinations, permutations, product
from math import comb, isqrt
from pathlib import Path
import sys


def square_graph(sites):
    adj = {v: set() for v in sites}
    for u, v in combinations(adj, 2):
        if isqrt(u+v)**2 == u+v:
            adj[u].add(v)
            adj[v].add(u)
    return adj


def distances(graph, root):
    values = {root: 0}
    queue = deque([root])
    while queue:
        u = queue.popleft()
        for v in graph[u]:
            if v not in values:
                values[v] = values[u]+1
                queue.append(v)
    return values


def wiener(graph):
    return sum(sum(distances(graph, u).values()) for u in graph)//2


def pentagons(graph, mark):
    count = 0
    for a, b, c, d in permutations(set(graph)-{mark}, 4):
        if a < d and all(v in graph[u] for u,v in zip((mark,a,b,c,d),(a,b,c,d,mark))):
            count += 1
    return count


def check(condition):
    if not condition:
        raise ValueError("Square-sum witness check failed")


def check_square(path, arm, close, extend, contacts, mark, gain, bystanders=()):
    base = path+arm+bystanders
    first, second = wiener(square_graph(path)), wiener(square_graph(arm))
    for c,s in product((0,1), repeat=2):
        observed = square_graph(base + ([close] if c else []) + ([extend] if s else []))
        expected = {frozenset((u,v)) for seq in (path,arm,bystanders) for u,v in zip(seq,seq[1:])}
        if c:
            expected.update(frozenset((close,v)) for v in contacts)
        if s:
            expected.add(frozenset((extend,arm[-1])))
        check(expected=={frozenset((u,v)) for u in observed for v in observed[u]})
        component = {v:observed[v] for v in distances(observed,mark)}
        row = {v:observed[v] for v in distances(observed,arm[0])}
        check((2*(wiener(component)-first),wiener(row)-second,pentagons(component,mark))
              == (2*gain*c,gain*s,c))


def companion_tournament():
    prior = Path(__file__).resolve().parents[1] / "prime_transport_fifth_repair_20261203"
    sys.path.insert(0, str(prior))
    from repair_family import (core, hamilton_count, indices, prefixes, ranked_suffix,
                               rooted_fives, rooted_profile)

    upper = ((188,137,242,244,194,146,35,64), (148,137,242,245,130,147,51,64))
    lower = (188,341,208,294,488,326,9,106,197)
    heights = (17099,17129)
    ranks = ((5,14,15,18,34),(6,14,15,18,34))
    check([rooted_profile(port,7) for port in upper]==[(253,268,94),(257,264,64)])
    check([prefixes(port,7)[:3] for port in upper]==[(1,1,3),(1,1,4)])
    graphs = [core(5,port,7) for port in upper]
    check(tuple(hamilton_count(board) for board in graphs)==heights)
    cycles = tuple(rooted_fives(board,0) for board in graphs)
    check(cycles[1]==cycles[0]+1)
    hosts = [ranked_suffix(board,20,row[:-1]) for board,row in zip(graphs,ranks)]
    marks = (15,16,17,18,0)
    for H,row,host in zip(heights,ranks,hosts):
        check(tuple(indices(host,marks))==row)
        check(2*sum(comb(r+1,3) for r in row)+1==H)
    changed = [(u,v) for u,neighbors in enumerate(hosts[0]) for v in range(len(hosts[0]))
               if neighbors>>v & 1 and not hosts[1][u]>>v & 1]
    check(len(changed)==4 and sum(max(e)<15 for e in changed)==3)
    check(heights[1]==7*2447 and all(2447%d for d in range(2,isqrt(2447)+1)))
    check(hamilton_count(lower)==2447)
    lo_rows = (2,3,8,10,18)
    lo_host = ranked_suffix(lower,18,lo_rows)
    check(tuple(indices(lo_host,range(9,14)))==lo_rows)
    check(2*sum(comb(r+1,3) for r in lo_rows)+1==2447)
    print("Companion heights, rooted pentagons, and physical arcs:",heights,cycles,changed)


if __name__=="__main__":
    check_square([10,6,3,1,8],[2,7,9],15,16,[1,10],1,6,[12,4,5,11])
    check_square([23,13,12,4,21,15,1,8],[14,22,27,9,7],28,29,[8,21],21,15,[])
    check([wiener(square_graph(range(1,n+1))) for n in range(14,20)]==[419,488,601,703,818,915])
    old = list(range(1,13))
    check([wiener(square_graph(old + [16,17,18][:n])) for n in range(4)]==[34,40,55,63])
    check(wiener(square_graph(old+[15,16]))==46)
    check(square_graph(range(1,20))[19]=={6,17})
    print("Both labelled squares, full prefixes through 19, and the one-neighbor forest verified.")
    companion_tournament()
