"""Direct girth and square checks on every two-strip trade at one HS root."""
from collections import Counter
from itertools import combinations
from pathlib import Path
import sys
sys.path.insert(0, str(Path(__file__).resolve().parent.parent / 'moore57_thirteen_20261125'))
from moore_chart import hoffman_edge


def square_count(rows):
    twice = 0
    for b, neighbors in enumerate(rows):
        for a in range(b):
            common = (rows[a] & neighbors).bit_count()
            if (neighbors >> a) & 1:
                assert common == 0
            twice += common * (common - 1) // 2
    assert twice % 2 == 0
    return twice // 2


def controls(graph, all_roots=False):
    n=len(graph)
    d=len(graph[0])
    original=[sum(1 << y for y in row) for row in graph]
    histogram, origins = Counter(), Counter()
    for root in (range(n) if all_roots else (0,)):
        branches={h: graph[h] - {root} for h in graph[root]}
        for i, leaves in branches.items():
            for j,k in combinations(sorted(branches.keys() - {i}),2):
                def project(v, h): return next(iter(graph[v] & branches[h]))
                a={x: project(x,j) for x in leaves}
                b={x: project(x,k) for x in leaves}
                target_a={x:project(b[x],j) for x in leaves}
                target_b={x:project(a[x],k) for x in leaves}
                inverse_a={y:x for x,y in a.items()}
                perm={x:inverse_a[target_a[x]] for x in leaves}
                left=set(leaves)
                orbits=[]
                while left:
                    cycle=[]
                    y=min(left)
                    while y in left:
                        cycle.append(y)
                        left.remove(y)
                        y=perm[y]
                    assert y==cycle[0] and len(cycle)>=2
                    orbits.append(cycle)
                    if len(cycle)==2: origins[root]+=1
                if root!=0: continue
                for mask in range(1,1<<len(orbits)):
                    rows=original.copy()
                    size=long=0
                    for c,cycle in enumerate(orbits):
                        if not mask>>c&1: continue
                        size+=len(cycle)
                        if len(cycle)>2: long+=len(cycle)
                        for x in cycle:
                            for v in (a[x],target_a[x],b[x],target_b[x]):
                                rows[x]^=1<<v
                                rows[v]^=1<<x
                    assert all(row.bit_count()==d for row in rows)
                    squares=square_count(rows)
                    assert squares==2*(d-3)*size+long
                    histogram[size,long,squares]+=1
    return histogram, origins


if __name__=='__main__':
    graph=[{w for w in range(50) if hoffman_edge(v,w)} for v in range(50)]
    histogram, origins=controls(graph,True)
    print('Root zero: changed sheets, sheets on long cycles, squares, frequency')
    for key,count in sorted(histogram.items()): print(*key,count)
    print('Rooted two-sheet moves', sum(origins.values()),
          'induced Petersen graphs', sum(origins.values())//30)
    assert sum(origins.values())%30==0
