"""All strong order-eight donors for the two primes and their sevenfold targets."""
from collections import Counter, defaultdict
import csv
from itertools import combinations
from pathlib import Path
import subprocess
import sys
import tempfile

HERE = Path(__file__).resolve().parent
ARCHIVE = HERE.parent / 'a000568_intransitivity_families_20261026' / 'data'


def profiles(exe, masks, screen=False):
    data = ''.join(f'{n} {mask}\n' for n, mask in masks)
    output = subprocess.run([exe] + (['screen'] if screen else []), input=data,
                            text=True, capture_output=True, check=True)
    records = {}
    for line in output.stdout.splitlines():
        n, mask, h, strong, *fields = map(int, line.split())
        records[n, mask] = h, strong, list(zip(*[iter(fields)] * 4))
    return records


def archive(n):
    with (ARCHIVE / f'classes_n{n}.tsv').open() as f:
        return [(int(row['key']), int(row['H'])) for row in csv.DictReader(f, delimiter='\t')
                if row['ncomp'] == '1']


def inverse_rows(receivers):
    for p in (211, 421):
        possible = set()
        for a in range(75, p + 1, 2):
            for h, r, s in receivers:
                if a*h > p:
                    continue
                for hh, rr, ss in receivers:
                    if s != ss or a*hh > 7*p:
                        continue
                    # Subtract the two landing equations. Equal responses
                    # would require the exceptional constant equality below.
                    rem = 6*p - a*(hh-h)
                    if rr == r:
                        assert rem != 0
                        continue
                    if rem % (rr-r):
                        continue
                    b = rem // (rr-r)
                    es = a*h+b*r-p
                    if b >= a and es % s == 0 and 0 < es // s < a:
                        possible.add((a, b, es//s))
        assert possible == {(3*e, p-2*e, e) for e in range(25, p//5+1, 2)}
        print('All compatible normalized signatures at orders >=9:',p,len(possible))


def check_witnesses():
    sys.path.insert(0, str(HERE.parent / 'chanpak_absolute_entropy_27_31_33'))
    import tail_targets as t
    cases = [(211,72097921,72097923,3,73,144,6,4,1,0,0,(62,1)),
             (421,72089604,72089606,7,73,73,17,2,3,2,0,(27,1)),
             (421,176177809,176178065,6,219,239,37,4,1,0,0,(55,4)),
             (2947,54542472,54804616,7,87,88,36,4,5,516,4,(55,0))]
    for p,m,M,u,a,b,e,d,n,r,v,factor in cases:
        lower, upper = t.tournament(8,m), t.tournament(8,M)
        kernel = t.Kernel(upper,lower,u,a,b,e,d)
        assert t.profiles(upper)[u][:3] == (a,b,e-d)
        assert t.profiles(lower)[u][:3] == (a,b,e)
        assert t.endpoint_factor(kernel) == factor
        receiver = t.tournament(n,r)
        assert t.profiles(receiver)[v][5] == 1
        ordered = t.reindex(receiver,tuple(i for i in range(n) if i!=v)+(v,))
        counts = [t.path_counts(board)[0][-1] for board in t.switched(ordered,0,kernel)]
        assert counts == [p+d,p]
        if (p,d) in ((421,4),(2947,4)):
            verts = (2,5,6,3,0) if p==421 else (0,5,6,2,4)
            common = t.tournament(5,952)
            assert t.reindex(lower,verts) == t.reindex(upper,verts) == common
            assert t.profiles(common)[0][5] == 4
    print('Literal common factors 4 and 1: 425→421 and 2951→2947.')


def search(exe):
    lower_masks = [(8, m) for m, h in archive(8) if h <= 421]
    receiver_masks = [(n, m) for n in (7, 8) for m, h in archive(n) if h <= 65]
    for n in range(1, 7):
        graphs = subprocess.check_output(['gentourng', '-cq', str(n)], text=True)
        for line in graphs.splitlines():
            receiver_masks.append((n, sum((b == '0') << k for k,b in enumerate(line))))
    data = profiles(exe, set(lower_masks + receiver_masks))
    receivers = {}
    for n, mask in receiver_masks:
        h, strong, grades = data[n, mask]
        assert strong
        for v, (_, _, r, s) in enumerate(grades):
            receivers.setdefault((h, r, s), (n, mask, v))
    inverse_rows(receivers)
    singles = defaultdict(list)
    for n, mask in lower_masks:
        a, strong, grades = data[n, mask]
        assert strong
        for u, (b, e, _, _) in enumerate(grades):
            for p in (211, 421):
                for h, r, s in receivers:
                    if a*h <= p and a*h + b*r - e*s == p:
                        singles[p].append((n, mask, u, a, b, e, h, r, s))
    options = {(n, mask ^ (1 << k)) for group in singles.values()
               for n, mask, *_ in group for k in range(n*(n-1)//2)}
    after = profiles(exe, options)
    totals = Counter()
    first = {}
    for p, group in singles.items():
        for n, mask, u, a, b, e, h, r, s in group:
            for k, edge in enumerate(combinations(range(n), 2)):
                upper = mask ^ (1 << k)
                a0, strong, grades = after[n, upper]
                b0, e0, _, _ = grades[u]
                if not (strong and a0 == a and b0 == b and e0 < e):
                    continue
                d = e - e0
                witness = (n, mask, upper, u, edge, (a,b,e,d), receivers[h,r,s])
                totals[p, 'single'] += 1
                first.setdefault((p, 'single'), witness)
                for h1, r1, s1 in receivers:
                    if s == s1 and a*h1 + b*r1 - e*s == 7*p:
                        totals[p, 'paired'] += 1
                        first.setdefault((p, 'paired'), (witness, receivers[h1,r1,s1]))
    for p in (211, 421):
        print('p',p,'lower-profile candidates',len(singles[p]), 'balanced witnesses',
              totals[p,'single'], 'common-donor paired witnesses',totals[p,'paired'])
        print('single',first.get((p,'single')), 'paired', first.get((p,'paired')))
    assert [totals[p,'single'] for p in (211,421)] == [1,2]
    assert all(totals[p,'paired']==0 for p in (211,421))
    check_witnesses()
    return totals, first


def nine(exe):
    bits = str.maketrans('01','10')
    graphs = subprocess.check_output(['gentourng','-cq','9'],text=True).splitlines()
    masks = [(9,int(line.translate(bits)[::-1],2)) for line in graphs]
    candidates = profiles(exe, masks, screen=True)
    totals = Counter()
    for (n,m),(a,_,grades) in candidates.items():
        neighbors = profiles(exe, [(n,m^(1<<k)) for k in range(n*(n-1)//2)])
        for u,(b,e,_,_) in enumerate(grades):
            p = b+2*e
            if 3*e != a or p not in (211,421):
                continue
            totals[p,'rooted'] += 1
            for (_,upper),(aa,strong,new) in neighbors.items():
                bb,ee,_,_ = new[u]
                if strong and (aa,bb)==(a,b) and ee<e:
                    totals[p,'balanced'] += 1
                    print('Matched order-nine donor',p,m,upper,u,a,b,e,e-ee)
    print('Order-nine strong classes',len(masks),'candidate boards',len(candidates),'hits',dict(totals))
    assert len(masks) == 178133 and set(candidates) == {(9,17179869260)}
    assert totals[211,'rooted'] == 1 and not totals[211,'balanced'] and not totals[421,'rooted']
    return totals


def individual_211(exe, dst):
    from ear_donors import extend
    ears = str(Path(dst) / 'ears')
    subprocess.run(['c++','-std=c++17','-O3',str(HERE/'low_ears.cpp'),'-o',ears],check=True)
    parents = [(8,m) for m,h in archive(8) if h <= 249]
    for n, expected in [(9,4),(10,0)]:
        parents, _ = extend(ears,parents)
        candidates = []
        for (order,m),(a,_,grades) in profiles(exe,parents).items():
            for u,(b,e,_,_) in enumerate(grades):
                if a + b - e == 211:
                    candidates.append((m,u,a,b,e))
        assert len(candidates) == expected
        for m,u,a,b,e in candidates:
            changes = [(n,m^(1<<k)) for k in range(n*(n-1)//2)]
            for aa,strong,rows in profiles(exe,changes).values():
                bb,ee,_,_ = rows[u]
                assert not (strong and (aa,bb)==(a,b) and ee<e)
        print('Individual 211, donor order',n,':',len(candidates),'candidate roots, zero drops.')


if __name__ == '__main__':
    with tempfile.TemporaryDirectory() as dst:
        exe = str(Path(dst) / 'profiles')
        subprocess.run(['c++','-std=c++17','-O3',str(HERE/'donor_profiles.cpp'),'-o',exe],check=True)
        search(exe)
        nine(exe)
        individual_211(exe, dst)
