"""Enumerate all order-nine separate-view collisions. Requires gentourng, C++17, NumPy."""
from collections import Counter
from itertools import combinations
from pathlib import Path
import csv
import gzip
import os
import subprocess
import tempfile

import numpy as np

HERE = Path(__file__).resolve().parent
ROOT = HERE.parents[2]
N = 9
EDGES = [(i,j) for i,j in combinations(range(N),2) if i + 1 < j]


def stars(graph):
    rows = [0] * N
    for x, (i,j) in zip(graph, combinations(range(N),2)):
        if x == '0':
            i,j = j,i
        rows[i] |= 1 << j

    def words(path, remaining):
        if not remaining:
            yield sum(((rows[path[i]] >> path[j]) & 1) << k for k,(i,j) in enumerate(EDGES))
            return
        feasible = remaining if not path else remaining & rows[path[-1]]
        while feasible:
            bit = feasible & -feasible
            feasible ^= bit
            yield from words(path + (bit.bit_length()-1,), remaining ^ bit)

    own = set(words((), (1 << N)-1))
    reflect = [EDGES.index((8-j,8-i)) for i,j in EDGES]
    merged = own | {sum(((x >> i) & 1) << k for i, k in enumerate(reflect)) for x in own}
    star_mask = [sum(1 << k for k,e in enumerate(EDGES) if v in e) for v in range(N)]
    return len(merged), [Counter(x & m for x in merged) for m in star_mask]


def mass_two():
    def stacks(pos,n):
        if pos >= n:
            yield ()
            return
        yield from stacks(pos+1,n)
        if pos+3 <= n:
            for remainder in stacks(pos+3,n):
                yield (pos,) + remainder

    total, distinct = [], []
    for n in range(3,11):
        keys = []
        for tri in stacks(0,n):
            reverse = tuple(n-3-i for i in reversed(tri))
            if tri >= reverse:
                continue
            x,y = [sum(1 << i for i in starts) for starts in (tri,reverse)]
            masks = [(1 << i) | (1 << (i-2) if i>=2 else 0) for i in range(n)]
            keys.append(tuple(tuple(sorted((x & m,y & m))) for m in masks))
        total.append(len(keys))
        distinct.append(len(set(keys)))
    assert total == [0,1,1,2,3,5,7,12] and distinct == [0,1,1,2,3,5,7,11]
    print('Mass-two stars: all seven owners distinct at n=9; 12 owners / 11 views at n=10.')


def census():
    with tempfile.TemporaryDirectory() as tmp:
        executable = Path(tmp)/'views9'
        graphs = Path(tmp)/'graphs'
        subprocess.run([os.environ.get('CXX','c++'), '-std=c++17','-O3',
                        str(HERE/'views_order9.cpp'), '-o',str(executable)],check=True)
        subprocess.run(['gentourng','-q','9',str(graphs)],check=True)
        with graphs.open('rb') as stdin:
            result = subprocess.run([str(executable)],stdin=stdin,stdout=subprocess.PIPE,check=True)
        records = np.frombuffer(result.stdout, dtype=np.uint64).reshape((-1,19))
        names = graphs.read_text().splitlines()
    heights, tally = records[:,0], records[:,1:17]
    prior = ROOT/'04-computation/experiments/tiling_line_metagraph_n9_20261020_classes_n9.tsv.gz'
    with gzip.open(prior,'rt') as f:
        reference = list(csv.DictReader(f,delimiter='\t'))
    assert Counter(heights) == Counter(int(r['H']) for r in reference)
    fixed = sum(int(r['SC']) for r in reference)
    assert (len(heights),fixed,int(sum(map(int,heights)))) == (191536,2752,270447284)
    denominators = 2*heights[:,None]
    g = np.gcd(denominators,tally)
    key = (tally//g)*(int(denominators.max())+1) + denominators//g
    representatives,index,sizes = np.unique(key,axis=0,return_inverse=True,return_counts=True)
    assert Counter(sizes.tolist()) == {1:2752,2:94388,4:2}
    # Every singleton is self-converse. These account for all self-converse
    # classes, leaving one merged node per double group and two per quadruple.
    special = []
    for label in np.flatnonzero(sizes>2):
        entries = [stars(names[i]) for i in np.flatnonzero(index==label)]
        mass = entries[0][0]
        assert all(s == mass for s,_ in entries)
        profiles = []
        for _, star in entries:
            if star not in profiles:
                profiles.append(star)
        assert len(profiles)==2 and profiles[0][0]!=profiles[1][0]
        special.append(mass)
    assert sorted(special)==[438,1290]
    print('97144 merged owners: 97142 complete marginal profiles; collision masses 438 and 1290.')
    edges = [e for e in EDGES if sum(e)<=8]
    short = [k for k,(i,j) in enumerate(edges) if j-i==2]
    # For an injective menu all four short slots are mandatory. They are
    # mandatory also to distinguish the 97142 different marginal vectors.
    for extra,(expected_best,expected_wins) in enumerate([(97128,0),(97141,0),(97142,5)]):
        scores = []
        for menu in combinations([i for i in range(len(edges)) if i not in short],extra):
            matrix = representatives[:,short+list(menu)].copy()
            packed = matrix.view(np.dtype((np.void,matrix.dtype.itemsize*matrix.shape[1]))).ravel()
            scores.append(len(np.unique(packed)))
        assert max(scores)==expected_best and scores.count(97142)==expected_wins
    star_hashes = records[:,17:]
    star_gcd = np.gcd(denominators,star_hashes)
    features = np.column_stack((star_hashes//star_gcd, denominators//star_gcd))
    assert len(np.unique(features, axis=0)) == 97144
    print('Exact expected functions of the position-2 and position-3 stars distinguish all 97144 nodes.')
    print('Six marginal frequencies separate all marginal profiles. One endpoint-star law resolves both collisions.')


if __name__ == '__main__':
    mass_two()
    census()
