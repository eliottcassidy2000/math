"""All strong donors of orders ten and eleven with H<=249 for the paired-prime ray."""
from collections import Counter
from itertools import combinations
from pathlib import Path
import argparse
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


def small_receivers(exe):
    masks = []
    for n in range(1,6):
        output = subprocess.check_output(['gentourng','-cq',str(n)],text=True)
        for word in output.splitlines():
            masks.append((n,sum((c == '0') << i for i,c in enumerate(word))))
    signatures = {(h,r) for h,_,marks in profiles(exe,masks).values() if h <= 11
                  for _,_,r,s in marks if s == 1}
    assert len(signatures) == 13
    return signatures


def independent_1477(exe, boards, receivers):
    roots = neutral = drop_four = 0
    for (n,mask),(a,_,marks) in profiles(exe,boards).items():
        candidates = [(u,b,e) for u,(b,e,_,_) in enumerate(marks)
                      if e >= 4 and any(a*h + b*r - e == 1477 for h,r in receivers)]
        if not candidates:
            continue
        after = profiles(exe, [(n,mask ^ (1<<k)) for k in range(n*(n-1)//2)])
        for u,b,e in candidates:
            roots += 1
            for other,_,new_marks in after.values():
                bb,ee,_,_ = new_marks[u]
                if (other,bb) == (a,b):
                    neutral += 1
                    drop_four += e - ee == 4
    print('1477 marked candidates, neutral flips, drops of four:',roots,neutral,drop_four)
    return roots,drop_four


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--independent-1477', action='store_true',
                        help='also check drop four with a separate donor landing at 1477')
    args = parser.parse_args()
    parents = [(8,m) for m,h in archive(8) if h <= 249]
    with tempfile.TemporaryDirectory() as tmp:
        ears, donor = Path(tmp)/'ears', Path(tmp)/'donor'
        for target, source in [(ears,'low_ears.cpp'),(donor,'donor_profiles.cpp')]:
            subprocess.run(['c++','-std=c++17','-O3',str(HERE/source),'-o',target],check=True)
        receivers = small_receivers(donor) if args.independent_1477 else set()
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
            if args.independent_1477 and n in (10,11):
                assert independent_1477(donor,parents,receivers) == ((9,0) if n == 10 else (0,0))


if __name__ == '__main__':
    main()
