"""All strong donors of orders ten and eleven with H<=249 for the paired-prime ray."""
from collections import Counter
from itertools import combinations
from pathlib import Path
import subprocess
import tempfile

from donors import archive, profiles

HERE = Path(__file__).resolve().parent


def mask_from_digraph6(word):
    n = word[1] - 63
    data = [value - 63 for value in word[2:]]
    def arc(u, v):
        index = u * n + v
        return data[index // 6] >> (5 - index % 6) & 1
    return n, sum(arc(v,u) << i for i,(u,v) in enumerate(combinations(range(n),2)))


def extend(exe, parents):
    data = ''.join(f'{n} {m}\n' for n, m in parents).encode()
    raw = subprocess.run([exe], input=data, capture_output=True, check=True).stdout
    canon = subprocess.run(['labelg','-qz'], input=raw, capture_output=True, check=True).stdout
    return [mask_from_digraph6(w) for w in sorted(set(canon.splitlines()))], raw.count(b'\n')


def assess(exe, boards):
    counts = Counter()
    for (n, mask), (height, _, marks) in profiles(exe, boards, screen=True).items():
        neighbors = [(n, mask ^ (1 << k)) for k in range(n*(n-1)//2)]
        after = profiles(exe, neighbors)
        for u, (b, e, _, _) in enumerate(marks):
            p = b + 2 * e
            if 3*e != height or p not in (211, 421):
                continue
            counts[p,'roots'] += 1
            print('Candidate root:',n, mask, u, height, b, e, p)
            for (_, changed), (other, strong, roots) in after.items():
                bb, ee, _, _ = roots[u]
                if other == height and bb == b:
                    counts[p,'neutral'] += 1
                    assert ee == e
                if other == height and bb == b and ee < e:
                    counts[p,'flips'] += 1
                    print('witness:', p, n, mask, changed, u, height, b, e, e-ee, strong)
    return counts


def main():
    parents = [(8,m) for m,h in archive(8) if h <= 249]
    with tempfile.TemporaryDirectory() as tmp:
        ears, donor = Path(tmp)/'ears', Path(tmp)/'donor'
        for target, source in [(ears,'low_ears.cpp'),(donor,'donor_profiles.cpp')]:
            subprocess.run(['c++','-std=c++17','-O3',str(HERE/source),'-o',target],check=True)
        print('Order 8 seeds:',len(parents),flush=True)
        assert len(parents) == 1597
        for n in (9,10,11):
            parents, raw = extend(ears,parents)
            print('Order',n, 'retained labelled extensions',raw, 'ordinary classes',len(parents), flush=True)
            assert (raw,len(parents)) == {9:(6340,1094),10:(2168,380),11:(119,19)}[n]
            counts = assess(donor,parents)
            print('Root and flip counts:',dict(counts),flush=True)
            assert (counts[211,'roots'],counts[421,'roots']) == {9:(1,0),10:(0,1),11:(0,0)}[n]
            assert (counts[211,'neutral'],counts[421,'neutral']) == {9:(2,0),10:(0,1),11:(0,0)}[n]
            assert counts[211,'flips'] == counts[421,'flips'] == 0


if __name__ == '__main__':
    main()
