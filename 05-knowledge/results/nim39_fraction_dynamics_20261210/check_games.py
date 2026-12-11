"""Check the line-ghost histograms and enumerate the green flag game by mex."""

from collections import Counter, defaultdict
from functools import cache
from itertools import combinations, permutations, product
from math import gcd


GHOST = {
    (3, 2): 1, (3, 1): -1, (2, 3): -1, (2, 0): 1,
    (1, 3): 1, (1, 0): -1, (0, 2): -1, (0, 1): 1,
}


def histogram(board, size, shift=0, column_shift=0):
    result = [0] * size
    for (row, col), mass in board.items():
        result[((row + shift) % size) ^ ((col + column_shift) % size)] += mass
    return result


def translate(row, col):
    return {(row + i, col + j): value for (i, j), value in GHOST.items()}


def line_totals(board):
    scans = Counter()
    for (i, j), mass in board.items():
        for direction, address in enumerate((i, j, i + j, i - j)):
            scans[direction, address] += mass
    return +scans


def rank(rows, modulus=None):
    """Exact incremental row rank over Q or F_p, with fixed pivot columns."""
    pivots = {}
    for values in rows:
        row = list(values) if modulus is None else [v % modulus for v in values]
        for column in range(len(row)):
            if not row[column]:
                continue
            if column not in pivots:
                pivots[column] = row
                break
            base = pivots[column]
            a, b = base[column], row[column]
            row = [a * v - b * w for v, w in zip(row, base)]
            if modulus is None:
                divisor = gcd(*row)
                if divisor > 1:
                    row = [v // divisor for v in row]
            else:
                row = [v % modulus for v in row]
    return len(pivots)


def check_board():
    for depth in range(2, 6):
        size = 1 << depth
        rows = [histogram(translate(i, j), size)
                for i, j in product(range(size - 3), repeat=2)]
        dims = tuple(size - rank(rows, modulus) for modulus in (None, 2, 3))
        assert dims == (2 * depth, 3 * depth - 2, 2 * depth)
        print(f"size {size}: dimensions over Q, F2, F3 = {dims}")

    for depth in (2,3,4):
        size = 1 << depth
        ghosts = [translate(i,j) for i,j in product(range(size-3),repeat=2)]
        shifts = (product(range(size), repeat=2) if size <= 8 else
                  ((i,j) for i in range(size) for j in (0,i,(i+size//2)%size)))
        for shift, column_shift in shifts:
            rows = [histogram(g,size,shift,column_shift) for g in ghosts]
            dims = tuple(size-rank(rows,field) for field in (None,2,3))
            assert dims == (2*depth,3*depth-2,2*depth)
    print("independent row and column shifts preserve the ghost dimensions")

    for depth in (3,4,5):
        size = 1 << depth
        ghosts = [translate(i,j) for i,j in product(range(size-3),repeat=2)]
        for slope in range(1,size,2):
            rows = []
            for ghost in ghosts:
                values = [0]*size
                for (i,j), coefficient in ghost.items():
                    values[((slope*i+1)%size) ^ ((j+2)%size)] += coefficient
                rows.append(values)
            level = max(r for r in range(1,depth+1) if slope % (1<<r) in (1,(1<<r)-1))
            assert size-rank(rows) == 2*level
    print("odd affine slope layer counts for all residues through size 32")


    for offset, expected in [
        ((0, 1), [0, -1, 1, 0, 0, 1, -1, 0]),
        ((1, 2), [0, 1, 1, 0, 0, -1, -1, 0]),
    ]:
        ghost = translate(*offset)
        padding = [cell for cell in product(range(8), repeat=2)
                   if cell not in ghost][:35]
        boards = []
        for sign in (1, -1):
            cells = [cell for cell, value in ghost.items() if value == sign]
            board = dict.fromkeys(cells + padding, 1)
            assert len(board) == 39
            boards.append(board)
        assert line_totals(boards[0]) == line_totals(boards[1])
        left, right = (histogram(board, 8) for board in boards)
        assert [v - w for v, w in zip(left, right)] == expected
    print("both integer ghost generators realized by two 39-one boards")


def nonlinear_phase_ranks():
    maps = [(0,)]
    for size in (2,4,8):
        old_size = size//2
        maps = [tuple(low[i]+old_size*(half ^ swap[i])
                      for half in (0,1) for i in range(old_size))
                for low in maps for swap in product((0,1),repeat=old_size)]
    size = 8
    walsh = [[(-1)**((v & x).bit_count()) for x in range(size)] for v in range(size)]

    def cycle(order):
        return [[sum(walsh[v][order[j]] *
                     (walsh[w][order[(j-1)%size]] + walsh[w][order[(j+1)%size]])
                     for j in range(size)) for w in range(size)] for v in range(size)]

    base = cycle(range(size))
    maximum = {tuple(((sign*i+s)%size)^c for i in range(size))
               for sign,s,c in product((-1,1),range(size),range(size))}
    counts = Counter()
    for order in maps:
        changed = cycle(order)
        edges = [[] for _ in range(size)]
        dead = {v for v in range(size) if changed[v][v] != base[v][v]}
        for v,w in combinations(range(size),2):
            a,b = base[v][w],changed[v][w]
            if a == b == 0:
                continue
            if a == 0 or b not in (a,-a):
                dead.update((v,w))
                continue
            sign = 1 if a == b else -1
            edges[v].append((w,sign))
            edges[w].append((v,sign))
        signs = {}
        free = 0
        for root in range(size):
            if root in signs:
                continue
            signs[root] = 1
            stack = [root]
            alive = True
            while stack:
                v = stack.pop()
                if v in dead:
                    alive = False
                for w,sigma in edges[v]:
                    bit = sigma * signs[v]
                    if w in signs:
                        if signs[w] != bit:
                            alive = False
                    else:
                        signs[w] = bit
                        stack.append(w)
            free += alive
        ghosts = []
        for i,j in product(range(5),repeat=2):
            r = [0]*8
            for (a,b),v in GHOST.items():
                r[order[i+a]^(j+b)] += v
            ghosts.append(r)
        assert free == 8-rank(ghosts)
        assert (free == 6) == (order in maximum)
        counts[free] += 1
    assert counts == {4:96,6:32}
    print("all compatible permutations at size 8: 96 ranks four and 32 ranks six")


def nonlinear_sixteen_census():
    # The second half of every lift repeats the lower order with the high bit
    # toggled. Only a two-transition top-bit word can keep the primitive layer.
    def shifted_xors(size):
        return {tuple(((x+s)%size)^c for x in range(size))
                for s,c in product(range(size),repeat=2)}

    lower_maps = [(0,)]
    for n in (2,4,8):
        m = n//2
        lower_maps = [tuple(low[i]+m*(b^swaps[i])
                            for b in (0,1) for i in range(m))
                      for low in lower_maps for swaps in product((0,1),repeat=m)]
    words = [[(-1)**((a & x).bit_count()) for x in range(16)] for a in range(8,16)]
    def primitive_pairs(order):
        return {(i,j):sum(words[i][order[t]] *
                          (words[j][order[(t-1)%16]]+words[j][order[(t+1)%16]])
                          for t in range(16))
                for i in range(8) for j in range(i+1)}

    old = primitive_pairs(range(16))
    max8,max16 = shifted_xors(8),shifted_xors(16)
    counts = Counter()
    for low in lower_maps:
        low_rank = 6 if low in max8 else 4
        for swaps in range(256):
            signs = [((swaps>>i)&1) for i in range(8)]
            signs += [1-x for x in signs]
            turns = sum(signs[i-1] != signs[i] for i in range(16))
            if turns != 2:
                counts[low_rank] += 1
                continue
            order = tuple(low[i%8]+8*signs[i] for i in range(16))
            changed = primitive_pairs(order)
            equations = []
            for (i,j),a in old.items():
                b = changed[i,j]
                if i==j and a==b:
                    continue
                for x,y in ((i,j),(j,i)):
                    row = [0]*8
                    row[x] += a
                    row[y] -= b
                    equations.append(row)
            primitive_rank = 8-rank(equations)
            assert primitive_rank == (2 if order in max16 else 0)
            counts[low_rank+primitive_rank] += 1
    assert counts == {4:24576,6:8064,8:128}
    print("all 32768 compatible maps at size 16:",sorted(counts.items()))


def walsh_odd_correlations():
    for depth in range(3,8):
        size = 1 << depth
        for v in range(size//2,size):
            word = [(-1)**((v & x).bit_count()) for x in range(size)]
            divisor = 0
            for step in range(1,size,2):
                correlation = sum(word[x]*word[(x+step)%size] for x in range(size))
                assert correlation % 8 == 4
                divisor = gcd(divisor,correlation)
            assert divisor == 4
    print("odd-step Walsh correlations have gcd four through length 128")


def affine_eight_lattice():
    required = {(2,0,0,0), (0,0,0,2), (0,1,1,0), (0,1,-1,0)}
    ghosts = [translate(i,j) for i,j in product(range(5),repeat=2)]
    parity_direction = frozenset((1,2,5,6))
    for slope, offset, column in product((1,3,5,7),range(8),range(8)):
        seen = set()
        parity = set()
        for ghost in ghosts:
            values = [0]*8
            for (i,j), coefficient in ghost.items():
                values[((slope*i+offset)%8) ^ ((j+column)%8)] += coefficient
            assert values[4:] == [-v for v in values[:4]]
            a,b,c,d = values[:4]
            assert a%2 == d%2 == 0 and (b-c)%2 == 0
            seen.update((tuple(values[:4]),tuple(-v for v in values[:4])))
            parity.add(frozenset(i for i,v in enumerate(values) if v%2))
        assert parity == {frozenset(),parity_direction}
        if slope in (3,5):
            assert required <= seen
        else:
            assert all(not a and not d for a,b,c,d in seen)
    print("all 256 affine offset triples at eight: one common binary ghost and exact integral lattices")


def trailing_class(value, depth):
    parity = value & 1
    bits = value ^ (((1 << depth) - 1) if parity else 0)
    length = (bits & -bits).bit_length() - 1 if bits else depth
    return parity, length


def check_time_samples():
    for depth in range(2, 8):
        size = 1 << depth
        half = size // 2
        classes = [trailing_class(k, depth) for k in range(size)]
        counts = Counter(classes)
        # Distinct, nonconstant integer masses test simultaneous linear recovery.
        initial = [k * (k + 3) + 5 for k in range(size)]
        positions = list(range(size))
        recovered = {}
        for time in range(half // 2):
            reading = Counter()
            for k, y in enumerate(positions):
                reading[classes[y]] += initial[k]
            for k, y in enumerate(positions):
                if counts[classes[y]] == 1:
                    recovered[k] = reading[classes[y]]
            if time + 1 < half // 2:
                assert len(recovered) < size
            positions = [(3 * y + 1) % size for y in positions]
        assert [recovered[k] for k in range(size)] == initial
        if depth >= 3:
            a, b = 1, 1 + half
            for _ in range(size):
                assert classes[a] == classes[b]
                a, b = (3 * a - 1) % size, (3 * b - 1) % size
        if depth <= 5:
            for a in range(1, size, 2):
                for b in range(size):
                    images = {(classes[k], classes[(a * k + b) % size])
                              for k in range(size)}
                    preserves_classes = len(images) == len(counts)
                    preserves_centers = {b % half, (b - a) % half} == {0, half - 1}
                    assert preserves_classes == preserves_centers
    print("affine readings recover integer populations at the sharp + horizon "
          "through size 128; a hostile twin stays invisible under - at sizes 8..128")


def check_game():
    # Record the actual unit edges and the subtree mask each cut detaches.
    subtrees = []
    orbit_keys = []

    def grow(height):
        length = 1 if height == 0 else (1 << height) + 1
        start = len(subtrees)
        for offset in range(length):
            subtrees.append(0)
            orbit_keys.append((height, offset))
        if height:
            grow(height - 1)
            grow(height - 1)
        end = len(subtrees)
        for edge in range(start, start + length):
            subtrees[edge] = (1 << end) - (1 << edge)

    grow(3)
    full = (1 << len(subtrees)) - 1

    @cache
    def grundy(position):
        options = {grundy(position & ~removed)
                   for edge, removed in enumerate(subtrees)
                   if position & (1 << edge)}
        result = 0
        while result in options:
            result += 1
        return result

    assert grundy(full) == 9
    orbit_values = {}
    for edge, removed in enumerate(subtrees):
        key = orbit_keys[edge]
        value = grundy(full & ~removed)
        assert orbit_values.setdefault(key, value) == value
    expected = {3: list(range(9)), 2: [14, 13, 16, 15, 10],
                1: [22, 11, 12], 0: [18]}
    for height, values in expected.items():
        assert [orbit_values[height, i] for i in range(len(values))] == values
    assert len(subtrees) == 39
    assert len(set(orbit_values.values()) | {grundy(full)}) == 19
    print(f"full game nimber 9; 39 cuts, 18 option nimbers, "
          f"{grundy.cache_info().currsize} labeled reachable positions")


def diagonal_observer():
    exchanges = set()
    for r in range(5):
        for c in range(5):
            ghost = translate(r, c)
            projected = sorted(i for (i, j) in ghost if i == j)
            if projected:
                assert len(projected) == 2
                assert sum(ghost[i,i] for i in projected) == 0
                exchanges.add(tuple(projected))
    assert exchanges == {(1,3),(2,3),(2,4),(3,4),(3,5),(4,5),(4,6)}
    ghost = translate(0,1)
    shared = {(j,j) for j in (4,5,6)}
    candidates = [(i,j) for i in range(8) for j in range(8) if i != j and (i,j) not in ghost]
    shared.update(candidates[:32])
    boards = [{p:1 for p in shared | {q for q, value in ghost.items() if value == sign}}
              for sign in (1,-1)]
    assert all(len(b) == 39 for b in boards) and line_totals(boards[0]) == line_totals(boards[1])
    masks = [{i for i in range(8) if (i,i) in b} for b in boards]
    assert masks == [{3,4,5,6},{1,4,5,6}]
    for w in range(256):
        runs = [j for j in range(5) if (w >> j) & 15 == 15]
        assert bool(runs and runs[-1]-runs[0] >= 3) == ((w & 126) == 126 and bool(w & 129))
    print('Diagonal exchange graph; 39-stone matched scans', sorted(exchanges), masks)



def diagonal_probes():
    # A directed edge carries one of the two available signed ghost translates.
    exchange = defaultdict(list)
    for r in range(5):
        for c in range(5):
            g = {8*i+j: v for (i,j),v in translate(r,c).items()}
            diag = [(p//8, v) for p,v in g.items() if p//8 == p%8]
            if diag:
                a = next(i for i,v in diag if v == 1)
                b = next(i for i,v in diag if v == -1)
                exchange[a,b].append(g)
                exchange[b,a].append({p: -v for p,v in g.items()})

    supports = set()
    pair_lifts = defaultdict(list)
    size_counts = Counter()
    for a,b in combinations(range(1,7), 2):
        witnesses = [w for w in range(256) if ((w>>a)^(w>>b)) & 1 and
                     '1111' in f'{w:08b}' and '1111' not in f'{w^(1<<a)^(1<<b):08b}']
        assert witnesses
        common_diag = {9*i for i in range(8) if i not in (a,b) and witnesses[0] & (1<<i)}

        def extend(vertex, path, signed):
            if vertex == b:
                if any(abs(v)>1 for v in signed.values()):
                    return
                positive = {p for p,v in signed.items() if v == 1}
                negative = {p for p,v in signed.items() if v == -1}
                assert {p for p in positive if p%9 == 0} == {9*a}
                assert {p for p in negative if p%9 == 0} == {9*b}
                assert len(positive)==len(negative)
                p_mask = sum(1<<v for v in positive)
                n_mask = sum(1<<v for v in negative)
                pair_lifts[a,b].append((p_mask,n_mask))
                pair_lifts[b,a].append((n_mask,p_mask))
                support = positive | negative
                mask = sum(1<<v for v in support)
                assert mask not in supports
                supports.add(mask)
                size_counts[len(support)] += 1
                off = [p for p in range(64) if p%9 != 0 and p not in support]
                common = common_diag | set(off[:39-len(positive)-len(common_diag)])
                boards = [{divmod(p,8):1 for p in side | common} for side in (positive, negative)]
                assert all(len(w)==39 for w in boards) and line_totals(boards[0])==line_totals(boards[1])
                return
            for end in range(1,7):
                if end in path:
                    continue
                for move in exchange.get((vertex,end), ()):
                    after = signed.copy()
                    after.update(move)
                    extend(end, path | {end}, after)

        extend(a, {a}, Counter())
    assert size_counts == {8:14, 12:62, 14:8, 16:78, 18:28, 20:24, 22:8}

    def transversals(remaining, fuel, chosen=0):
        if not remaining:
            return {chosen}
        if not fuel:
            return set()
        target = min(remaining, key=int.bit_count)
        found = set()
        while target:
            bit = target & -target
            target ^= bit
            found |= transversals([w for w in remaining if not w & bit], fuel-1, chosen | bit)
        return found

    optimal = {sum(1<<(9*i) for i in range(1,7) if i != omit) for omit in range(1,7)}
    assert not transversals(supports,4) and transversals(supports,5) == optimal
    print('Five fixed probes for diagonal Snaky', len(supports), 'obstructions,',len(optimal),'optimal sets')
    diagonal_fibers(pair_lifts)

def diagonal_fibers(pair_lifts):
    def signed_sums(positives, negatives, index=0, p=0, n=0):
        if index == len(positives):
            yield p,n
            return
        for u,v in pair_lifts[positives[index], negatives[index]]:
            if not (p&u or n&v):
                yield from signed_sums(positives,negatives,index+1,(p&~v)|(u&~n),(n&~u)|(v&~p))

    cases = Counter()
    sign_size = []
    for k in (1,2,3):
        for pos in combinations(range(1,7),k):
            for neg in combinations(sorted(set(range(1,7))-set(pos)),k):
                if pos >= neg:
                    continue
                solutions = (q for order in permutations(neg) for q in signed_sums(pos,order))
                p,n = min(solutions,key=lambda q:q[0].bit_count())
                assert not p&n and p.bit_count()==n.bit_count()
                for cells,expected in [(p,pos),(n,neg)]:
                    assert tuple(i for i in range(8) if cells >> (9*i) & 1) == expected
                def scans(cells):
                    return line_totals({divmod(i,8):1 for i in range(64) if cells>>i & 1})
                assert scans(p)==scans(n)
                cases[k] += 1
                sign_size.append(p.bit_count())
    assert cases == {1:15, 2:45, 3:10} and max(sign_size) == 14
    forbidden = {(w^v)>>1 for w in range(256) for v in range(w) if (w&129)==(v&129)
                 and (w&126).bit_count()==(v&126).bit_count()
                 and ('1111' in f'{w:08b}') != ('1111' in f'{v:08b}')}
    assert forbidden == {x for x in range(1,64) if x.bit_count()%2==0}
    print('Balanced diagonal differences lifted',sum(cases.values()),'all 31 even XOR differences are informative')


def whole_board_linear_probes():
    # Every nonzero word of this binary subspace has a signed, integer-scan
    # preserving lift. The nth signature below is its positive part.
    generators = (0x0000000609090600, 0x0000001824241800,
                  0x0000304848300000, 0x3048483000000000, 0x006c82820082826c)
    positive_signs = """
    0000000401080200 0000001004200800 0000000c210c1200 0000200840100000 0000104401280200
    0000201044100800 00001044210c1200 2008401000000000 1040082401080200 1040082004200800
    1040082405280a00 2008601840100000 2008505401280200 1040282044100800 20085044210c1200
    006002020080800c 006002040188800c 0060021204a0880c 0060021405a8880c 0060220a4090800c
    0060124401a8800c 006022124490880c 00443084411a8824 202042120080800c 202042140188800c
    2020420a2084900c 2020420c218c900c 2020621a4090800c 2020525401a8800c 10208a6048069024
    20204a600594900c
    """.split()
    differences = [0]
    for g in generators:
        differences += [d ^ g for d in differences]
    assert len(set(differences)) == 32
    assert len(positive_signs) == 31

    def diagonal(board):
        return sum(((board >> (9 * i)) & 1) << i for i in range(8))

    def score(board):
        w = diagonal(board)
        starts = [i for i in range(5) if ((w >> i) & 15) == 15]
        return 0 if not starts else 1 + int(starts[-1] - starts[0] >= 3)

    def readings(board):
        return line_totals({divmod(i,8): 1 for i in range(64) if board & (1 << i)})

    for diff, signature in zip(differences[1:], positive_signs):
        positive = int(signature, 16)
        assert positive & ~diff == 0
        negative = diff ^ positive
        assert readings(positive) == readings(negative)
        p, n = diagonal(positive), diagonal(negative)
        assert 0 < p.bit_count() == n.bit_count() <= 3
        off = [i for i in range(64) if i % 9 != 0 and not (diff >> i) & 1]
        found = set()
        for common in range(256):
            if common & (p | n):
                continue
            shared = sum(1 << (9 * i) for i in range(8) if (common >> i) & 1)
            need = 39 - positive.bit_count() - common.bit_count()
            if not 0 <= need <= len(off):
                continue
            shared |= sum(1 << i for i in off[:need])
            first, second = positive | shared, negative | shared
            values = tuple(sorted((score(first),score(second))))
            if values in ((0,0),(0,1)) and values not in found:
                assert first ^ second == diff
                assert first.bit_count() == second.bit_count() == 39
                assert readings(first) == readings(second)
                found.add(values)
            if len(found) == 2:
                break
        assert found == {(0,0),(0,1)}
    print('Whole-board linear probes: a five-dimensional subspace with 31 double witnesses')


def adaptive_linear_cube():
    # Each pair is a switch with equal integer scans in both orientations.
    switches = ((0x0000080100100200, 0x0000021000010800),
                (0x02121000410c2000, 0x0409200012421000),
                (0x2004004008000000, 0x0840000420000000))
    used = 0
    for positive, negative in switches:
        assert positive & negative == 0 and not (positive | negative) & used
        used |= positive | negative
    charge = sum(positive.bit_count() for positive, _ in switches)
    off = [i for i in range(64) if i % 9 and not used & (1 << i)]
    shared = 1 | sum(1 << i for i in off[:38-charge])
    reference = None
    for bits in range(8):
        board = shared
        for z, (positive, negative) in enumerate(switches):
            board |= positive if bits & (1 << z) else negative
        reading = line_totals({divmod(i,8): 1 for i in range(64) if board & (1 << i)})
        if reference is None:
            reference = reading
        assert board.bit_count() == 39 and reading == reference
        word = sum(((board >> (9 * i)) & 1) << i for i in range(8))
        starts = [j for j in range(5) if ((word >> j) & 15) == 15]
        assert starts == ([0] if bits == 7 else [])
    print('Common-scan affine three-cube at weight 39: the score is AND of the hidden bits')


def modular_score_costs():
    # Coefficients count common-cube inputs giving each score-sum residue.
    for modulus in range(2,65):
        counts = [1] + [0] * (modulus - 1)
        for boards in range(1,81):
            counts = [7 * value + counts[i-1] for i, value in enumerate(counts)]
            assert sum(counts) == 8 ** boards
            content = min((v & -v).bit_length() - 1 for v in counts if v)
            expected = 0
            if modulus & (modulus - 1) == 0:
                expected = max(0, boards // (modulus // 2) - 1)
            assert content == expected
    print('Modular score sums: exact denominator law through modulus 64 and 80 boards')


def adaptive_diagonal():
    def target(w):
        return '1111' in f'{w:08b}'

    @cache
    def depth(words):
        if len({target(w) for w in words}) <= 1:
            return 0
        options = []
        for i in range(1,7):
            groups = [tuple(w for w in words if (w>>i)&1 == b) for b in (0,1)]
            if all(groups):
                options.append(1 + max(depth(g) for g in groups))
        return min(options)

    rows = []
    for a,b in [(0,0),(0,1),(1,1)]:
        rows.append([depth(tuple(w for w in range(256) if
                    (w & 1, w >> 7, (w & 126).bit_count()) == (a,b,k))) for k in range(7)])
    assert rows == [[0,0,0,0,3,2,0],[0,0,0,3,3,1,0],[0,0,0,3,3,0,0]]
    center = 0x179cd96798a6fbef
    differences = (0x00000a1d12030600,0x00000c12120c0000,0x000060a0c00c1418,
                   0x0000304848300000,0x184484c028300000)
    def scans(v):
        return line_totals({divmod(i,8):1 for i in range(64) if v>>i & 1})
    def read(v):
        return sum(((v>>(9*i))&1)<<i for i in range(8))
    assert read(center) == 15 and center.bit_count()==39
    for d in differences:
        q = center ^ d
        assert q.bit_count()==39 and scans(q)==scans(center) and not target(read(q))
    assert all(any(not (d & ((1<<i)|(1<<j))) for d in differences)
               for i,j in combinations(range(64),2))
    print('Adaptive diagonal Snaky cost', max(map(max, rows)), 'in one common scan fiber')

    def least_batch(words):
        yes = [w for w in words if target(w)]
        no = [w for w in words if not target(w)]
        for size in range(7):
            for positions in combinations(range(1,7),size):
                mask = sum(1<<i for i in positions)
                if {w&mask for w in yes}.isdisjoint({w&mask for w in no}):
                    return size
        raise AssertionError('the complete interior distinguishes all words')
    batch = [[least_batch(tuple(w for w in range(256) if
              (w & 1, w >> 7, (w & 126).bit_count()) == (a,b,k))) for k in range(7)]
             for a,b in [(0,0),(0,1),(1,1)]]
    assert batch == [[0,0,0,0,4,2,0],[0,0,0,3,4,1,0],[0,0,0,3,4,0,0]]
    fiber = [int(s,16) for s in (
        '17d2da738ca5fdef','17d4d96798a6fbef','17d4d96b8ab4f7ef','17d4e92fd096fbef',
        '17d4f12f8af0dfef','17d8abe51ce2dff7','17d8cb7986b4f7ef','1bcad97586b4f7ef',
        '279af2d31cc5fdef','279af2d515ccfbef','279cf1cb1ad4f7ef','2b9ad5f10ed4f7ef')]
    assert all(q.bit_count()==39 and scans(q)==scans(fiber[0]) for q in fiber)
    yes = [w for w in fiber if target(read(w))]
    no = [w for w in fiber if not target(read(w))]
    assert (len(yes),len(no)) == (5,7)
    for i,j,k in combinations(range(64),3):
        mask = (1<<i)|(1<<j)|(1<<k)
        assert {w&mask for w in yes} & {w&mask for w in no}
    print('Scan-dependent one-batch cost',max(map(max,batch)),'on a twelve-board common fiber')


if __name__ == "__main__":
    diagonal_observer()
    diagonal_probes()
    adaptive_diagonal()
    whole_board_linear_probes()
    adaptive_linear_cube()
    modular_score_costs()
    check_board()
    affine_eight_lattice()
    walsh_odd_correlations()
    nonlinear_phase_ranks()
    nonlinear_sixteen_census()
    check_time_samples()
    check_game()
