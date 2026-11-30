"""Exact witnesses and the optional labelled-chart census for CHILDREN.md."""
from itertools import combinations, permutations
from pathlib import Path
import argparse
import subprocess
import sys
import tempfile

PRIOR = Path(__file__).resolve().parent.parent / 'h23_sevenfold_flip_return_20261130'
sys.path.insert(0, str(PRIOR))
from return23 import flip, height, move_graph, strong_cores

SEED = (14, 60, 56, 48, 33, 1)
TREE = [
    (46, 124, 56, 48, 97, 0, 45),
    (190, 252, 184, 48, 224, 0, 173, 40),
    (510, 508, 184, 304, 480, 0, 428, 40, 164),
    (510, 252, 184, 48, 480, 0, 172, 40, 238),
    (1022, 1020, 184, 944, 992, 0, 428, 32, 164, 484),
    (1022, 1020, 440, 304, 992, 0, 428, 40, 160, 492),
    (1022, 764, 184, 176, 992, 0, 684, 32, 750, 172),
    (1022, 1020, 184, 48, 992, 0, 172, 40, 748, 236),
]
# The four pairs use the same labelled mark within each six- or eight-vertex pair.
PORTS = [
    ((38, 60, 56, 17, 33, 8), 4, 25, 34),
    ((2, 60, 57, 17, 33, 9), 4, 27, 34),
    ((246, 172, 120, 241, 226, 192, 130, 4), 0, 175, 952),
    ((240, 41, 123, 241, 98, 64, 130, 54), 0, 189, 476),
    ((118, 124, 88, 113, 96, 4, 32), 6, 29, 34),
    ((222, 236, 152, 240, 98, 197, 132, 16), 5, 203, 476),
    ((46, 20, 56, 50, 33, 2), 5, 31, 34),
]
# Additional (core, terminal out-neighbor mask, affine intercept, spacer slope).
EXTRA_PORTS = [
    ((46,28,56,48,33,2),32,33,34),
    ((86,124,120,113,32,65,16),4,35,136),
    ((30,44,56,48,34,1),4,37,68),
    ((110,124,88,112,33,68,16),48,39,136),
    ((170,508,409,368,353,452,389,24,129),130,217,7616),
    ((246,188,184,81,224,200,134,8),128,231,238),
    ((166,220,56,241,225,194,133,4),68,245,952),
    ((238,220,56,240,161,194,148,4),32,259,476),
    ((234,252,153,176,97,68,140,48),4,273,476),
]
ONE_FLIP = (2, 8, 3, 37, 15, 87, 31)


def require(test, message):
    if not test:
        raise ValueError(message)


def partial(d):
    n = 7 + d.bit_length()
    rows = list(SEED) + [0] * (n-6)
    rows[4] |= (1 << n) - (1 << 6)
    rows[6] = 1 << 2
    for i in range(7, n):
        rows[i] = (1 << i) - (1 << 7)
        if d & (1 << (n-1-i)):
            rows[i] |= 1 << 6
    return tuple(rows)


def compare(old, new):
    return [(i,j) for i,j in combinations(range(len(old)), 2)
            if (old[i]^new[i]) & (1<<j)]


def relaxed(rows, root):
    return tuple(row if i == root else row | (1<<root) for i,row in enumerate(rows))


def gap_set(rows, marks, k):
    n = len(rows)
    terminal = n + k
    out = [row | ((1 << (terminal+1)) - (1 << n)) for row in rows]
    out.extend((1 << (terminal+1)) - (1 << (i+1)) for i in range(n, terminal+1))
    result = tuple(out)
    for r in range(n):
        if (marks >> r) & 1:
            result = flip(result,r,terminal)
    return result


def gap(rows, root, k):
    return gap_set(rows,1<<root,k)


def even_correction(rows, marks):
    # Split after the unique vertex where the suffix begins. A full word is
    # counted if this suffix is even, begins and ends in the marks, and all
    # steps hold except (possibly) the step immediately before the suffix.
    n = len(rows)
    total = 0
    for word in permutations(range(n)):
        if not marks & (1<<word[-1]):
            continue
        bad = {i+1 for i,(u,v) in enumerate(zip(word,word[1:])) if not rows[u] & (1<<v)}
        if len(bad) > 1:
            continue
        for start in range(n%2,n,2):
            if marks & (1<<word[start]) and bad <= {start}:
                total += 1
    return total


STEM = [
    ((0,2),(0,5)), ((1,5),), ((0,5),(6,7)),
    ((1,5),(5,7)), ((0,2),(4,7)), ((5,7),(6,7)),
]


def verify_stem():
    core,root,_,_ = PORTS[0]
    labels = (0,1,2,4,6,3,5)
    chart = tuple(sum(1<<j for j,v in enumerate(labels) if TREE[0][u] & (1<<v)) for u in labels)
    padded = tuple(row | 64 for row in core) + (0,)
    require(flip(chart,2,4)==padded and height(chart)==height(padded)==25, 'chart stem entrance')
    rows = tuple(row | 128 for row in padded) + (0,)
    counts = [height(rows)]
    for edits in STEM:
        for i,j in edits:
            rows = flip(rows,i,j)
        counts.append(height(rows))
    require(counts==[25,27,29,33,41,59,93] and rows==gap(core,root,1), 'labelled stem')
    print('Fixed eight-vertex stem verified: 25, 27, 29, 33, 41, 59, 93.')


def verify():
    verify_stem()
    for d, board in enumerate(TREE):
        p = partial(d)
        require(height(p) == height(board) == 25+2*d, 'chart or tournament height')
        require(all(((board[i]>>j) ^ (board[j]>>i)) & 1
                    for i,j in combinations(range(len(board)),2)), 'tournament pairs')
        errors = sum((prescribed & ~actual).bit_count() for prescribed,actual in zip(p,board))
        flips = compare(TREE[d//2], board) if d else []
        require(errors <= (3 if d < 6 else 4) and len(flips) <= 1, 'chart defect or move')
        print(f'd={d}, H={height(board)}, prescribed disagreements={errors}, old flips={flips}')
    ports = PORTS + [(ONE_FLIP, 0, 25, 30), (flip(ONE_FLIP,3,4), 0, 27, 30)]
    for rows,r,h,b in ports:
        # Independent exhaustive word count: a comparison before r may fail.
        words = permutations(range(len(rows)))
        single = sum(all(v==r or (rows[u]>>v)&1 for u,v in zip(word,word[1:])) for word in words)
        require(height(rows)==h and height(relaxed(rows,r))==single==b, 'rooted coefficient')
        for k in (1,2,3):
            require(height(gap(rows,r,k))==h+(b<<k), 'realized spacer tournament')
    for rows,marks,intercept,slope in EXTRA_PORTS:
        measured = sum(height(relaxed(rows,r)) for r in range(len(rows)) if marks & (1<<r))
        require(measured==slope and height(rows)-2*even_correction(rows,marks)==intercept,
                'multi-mark spacer theorem')
        for k in (1,2,3):
            require(height(gap_set(rows,marks,k))==intercept+(slope<<k), 'actual multi-mark tournament')
    bypass = (478,508,312,496,480,449,388,4,128)
    middle = flip(bypass,7,5)
    require([height(bypass),height(middle),height(flip(middle,8,1))]==[217,351,1169],
            'two-flip 1169 bypass')
    require(len(compare(PORTS[0][0],PORTS[1][0]))==2, 'base retuning')
    require(len(compare(PORTS[2][0],PORTS[3][0]))==6, 'companion retuning')
    require(all(all(n%p for p in range(2,24)) for n in (569,571)), 'example primes')
    print('Rooted coefficients, spacer insertions and the paired fork verified.')


def ordered_sum(blocks):
    n = sum(map(len,blocks))
    rows = []
    for block in blocks:
        offset = len(rows)
        later = (1 << n) - (1 << (offset+len(block)))
        rows.extend((row<<offset) | later for row in block)
    return rows


def gaps(total, places):
    if places == 1:
        yield (total,)
    else:
        for a in range(total+1):
            for rest in gaps(total-a,places-1):
                yield (a,)+rest


def next_charts(old, d, budget):
    p = partial(d)
    n = len(old)
    target = 25+2*d
    edges = list(combinations(range(n),2))
    for mask in range(1 << n):
        base = tuple(row | (0 if mask & (1<<i) else (1<<n)) for i,row in enumerate(old)) + (mask,)
        for edit in [None,*edges]:
            rows = flip(base,*edit) if edit is not None else base
            if sum((given & ~actual).bit_count() for given,actual in zip(p,rows)) > budget:
                continue
            triangles = sum(bool(((rows[i]>>j)&1) == ((rows[j]>>k)&1) == ((rows[k]>>i)&1))
                            for i,j,k in combinations(range(n+1),3))
            if 1+2*triangles <= target and height(rows)==target:
                yield rows


def audit():
    cores = strong_cores()
    states, graph = move_graph(cores)
    roots = [s for s,h in states.items() if h == 25]
    first = {v for s in roots for v in graph[s] if states[v] == 27}
    next29 = {w for v in first for w in graph[v] if states[w] == 29}
    all27 = [s for s,h in states.items() if h == 27]
    forks = [s for s in all27 if {29,31} <= {states[v] for v in graph[s]}]
    require((len(roots),len(first),len(next29),len(all27),len(forks)) == (4,2,0,10,0),
            'global one-move shape obstruction')
    lines = []
    for n, h in [(7,25),(8,27),(9,29),(9,31)]:
        for blocks, count in states.items():
            spare = n-sum(map(len,blocks))
            if count != h or spare < 0:
                continue
            for padding in gaps(spare,len(blocks)+1):
                full = []
                for i,run in enumerate(padding):
                    full.extend([(0,)]*run)
                    if i < len(blocks):
                        full.append(blocks[i])
                lines.append(' '.join(map(str,[n,h]+ordered_sum(full))))
    with tempfile.TemporaryDirectory() as folder:
        binary = Path(folder) / 'chart_audit'
        src = Path(__file__).with_name('chart_audit.cpp')
        subprocess.run(['c++','-std=c++17','-O3',str(src),'-o',str(binary)],check=True)
        subprocess.run([str(binary)],input='\n'.join(lines)+'\n',text=True,check=True)
        gap_binary = Path(folder) / 'gap217'
        gap_src = Path(__file__).with_name('gap217.cpp')
        subprocess.run(['c++','-std=c++17','-O3',str(gap_src),'-o',str(gap_binary)],check=True)
        for n in range(3,10):
            with subprocess.Popen(['gentourng','-qc',str(n)],stdout=subprocess.PIPE) as inputs:
                subprocess.run([str(gap_binary),str(n)],stdin=inputs.stdout,check=True)
                require(inputs.wait()==0, 'strong-class generator')
    left = set(next_charts(TREE[1],2,3))
    right = set(next_charts(TREE[1],3,3))
    require(len(left)==2 and right=={TREE[3]}, 'choices at unique optimal 27 fork')
    reaches = [any(next_charts(TREE[3], d, 3)) for d in (6,7)]
    require(not all(reaches), 'absence of a full third-digit tree with budget three')
    print('Third-digit minimax chart defect = 4.')


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--audit', action='store_true', help='exhaust the small chart and move quotient')
    args = parser.parse_args()
    verify()
    if args.audit:
        audit()
