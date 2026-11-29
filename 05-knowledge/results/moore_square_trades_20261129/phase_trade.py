"""Triangle-safe signs on a fixed 28-sheet quotient of the 57-branch chart."""
from itertools import combinations

N, Q = 57, 28


def quotient(seed):
    edges = {}
    volts = [[0]*N for _ in range(N)]
    for i,j in combinations(range(N), 2):
        edges[i,j] = edges[j,i] = len(edges)//2
        seed = (1664525*seed + 1013904223) & 0xffffffff
        volts[i][j] = (seed >> 8) % Q
        volts[j][i] = -volts[i][j]
    return edges, volts


def short_rings(e, v):
    triangles, squares = [], []
    for a,b,c in combinations(range(N), 3):
        if (v[a][b]+v[b][c]+v[c][a]) % Q == 0:
            triangles.append((e[a,b],e[b,c],e[c,a]))
    for a,b,c,d in combinations(range(N), 4):
        for j,k,l in ((b,c,d),(b,d,c),(c,b,d)):
            if (v[a][j]+v[j][k]+v[k][l]+v[l][a]) % Q == 0:
                squares.append((e[a,j],e[j,k],e[k,l],e[l,a]))
    return triangles, squares


def phase_basis(triangles, n):
    pivots = {}
    for row in triangles:
        word = sum(1 << e for e in row)
        while word:
            i = word.bit_length()-1
            if i not in pivots:
                pivots[i] = word
                break
            word ^= pivots[i]
    coords = []
    free = 0
    for i in range(n):
        if i not in pivots:
            coord = 1 << free
            free += 1
        else:
            bits = pivots[i] ^ (1 << i)
            coord = 0
            while bits:
                b = bits & -bits
                bits ^= b
                coord ^= coords[b.bit_length()-1]
        coords.append(coord)
    return coords, free


def choose_phase(squares, coords, free):
    # A square first has a forced sign when its last free coordinate is set.
    buckets = [[] for _ in range(free)]
    columns = [bytearray((len(squares)+7)//8) for _ in range(free)]
    forced = 0
    for idx, (a,b,c,d) in enumerate(squares):
        word = coords[a]^coords[b]^coords[c]^coords[d]
        if not word:
            forced += 1
            continue
        buckets[word.bit_length()-1].append(word)
        while word:
            bit = word & -word
            word ^= bit
            columns[bit.bit_length()-1][idx//8] |= 1 << (idx%8)
    phase = 0
    for i,bucket in enumerate(buckets):
        odd = sum((phase & word).bit_count() % 2 for word in bucket)
        if 2*odd < len(bucket):
            phase |= 1 << i

    columns = [int.from_bytes(col, 'little') for col in columns]
    eliminated = 0
    for i,col in enumerate(columns):
        if (phase >> i) & 1:
            eliminated ^= col
    initial = eliminated.bit_count()
    moves = []
    while True:
        best_gain, best_col = max(((eliminated ^ col).bit_count()-eliminated.bit_count(), i)
                                  for i,col in enumerate(columns))
        if best_gain <= 0:
            break
        eliminated ^= columns[best_col]
        phase ^= 1 << best_col
        moves.append(best_gain)
    return phase, forced, initial, moves


def replay(seed, emit=False):
    e,v = quotient(seed)
    tri,sq = short_rings(e,v)
    coords,free = phase_basis(tri, N*(N-1)//2)
    f,forced,initial,moves = choose_phase(sq,coords,free)
    bits = [1^((f&z).bit_count()%2) for z in coords]
    assert all((bits[a]^bits[b]^bits[c])==1 for a,b,c in tri)
    final = sum((bits[a]^bits[b]^bits[c]^bits[d])==0 for a,b,c,d in sq)
    assert len(sq)-final == initial+sum(moves)
    assert 2*initial >= len(sq)-forced
    pinned = {i for row in tri for i in row}
    frozen_squares = sum(all(i in pinned for i in row) for row in sq)
    if emit:
        return [2*v[i][j]+bits[e[i,j]] for i,j in combinations(range(N),2)]
    return dict(seed=seed, closing_triangles=len(tri),rank=len(coords)-free,
                closing_squares=len(sq),forced=forced, pinned_strips=len(pinned),
                changed_pinned=sum(bits[i]==0 for i in pinned),
                single_strip_floor=56*frozen_squares, final_changed_strips=bits.count(0),
                before=56*len(sq),after_conditional=56*(len(sq)-initial),
                improving_moves=len(moves),after=56*final)


if __name__ == '__main__':
    import sys
    if sys.argv[1:] == ["--emit"]:
        print(*replay(29, emit=True))
    else:
        print(replay(29))
