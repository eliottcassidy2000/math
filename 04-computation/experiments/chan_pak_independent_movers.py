"""Independent movable blocks, from exact ordered path covers.

Use python3 -B 04-computation/experiments/chan_pak_independent_movers.py.
The finite part of the proof uses only four nine-vertex boards.
"""
from math import gcd, prod
from chan_pak_prescribed_answer import bits, read_code, strong
from chan_pak_paired_central import append


def slots(board):
    """Number of assignments into 1, 2 and 3 ordered paths, empties allowed."""
    n = len(board)
    size = 1 << n
    paths = [1] * size
    starts = [[0] * n for _ in paths]
    two = [0] * size
    for mask in range(size):
        for i in bits(mask):
            rest = mask ^ (1 << i)
            starts[mask][i] = sum(starts[rest][j] for j in bits(board[i] & rest)) if rest else 1
        if mask:
            paths[mask] = sum(starts[mask])
        part = mask
        while True:
            two[mask] += paths[part] * paths[mask ^ part]
            if not part:
                break
            part = (part - 1) & mask
    three = sum(a * two[size - 1 - m] for m, a in enumerate(paths))
    return paths[-1], two[-1], three


def close(interior):
    b = append(append([0], interior), [0])
    b[0] ^= 1 << (len(b) - 1)
    b[-1] |= 1
    return b


def check():
    rows = [
        ("101010111111111111100111111111111111", 541, 13868, 150807),
        ("101011111110000111111111111111100111", 541, 13868, 153207),
        ("111111001101111110111111111111111111", 611, 14884, 156921),
        ("110110011111111111111101101101111111", 611, 14884, 159321),
    ]
    for word, g, f, t in rows:
        board = read_code(9, word)
        assert strong(board) and slots(board) == (g, f, t)
        assert strong(close(board))
        assert slots(close(board))[:2] == (g + f, 4*f + 2*(t - g))
    x, y, z, w = (row[-1] for row in rows)
    assert x % 17 == z % 19 == 0
    assert (y*z*w) % 17 and (x*y*w) % 19
    g, f, t = 541*611, 13868*14884, x*z
    h, k = g + f, 4*f + 2*(t - g)
    support = prod([3, 5, 7, 11, 13, 17, 19, 23, 37, 61, 79, 131, 239])
    assert (g, f, t, h, k) == (330551, 206411312, 23664785247, 206741863, 48154554640)
    assert gcd(g, f) == gcd(h, support * k) == gcd(k, 7*11*239) == 1
    assert gcd(x*y*z*w, 7*11*239*h) == 1
    print("four profiles, independent ratios and chord closures OK", h, k)

    # An additional finite probe independent of how the asymptotic proof
    # chooses a progression. Check genuine transfers on the count pairs.
    used_g = used_f = 1
    for q in (3, 5, 7, 11, 13, 17, 19, 23, 29, 31, 37, 41, 43, 47, 53, 59):
        hq = g**q + f**q
        if gcd(hq, support * used_f) != 1:
            continue
        assert hq % h == 0 and gcd(hq//h, used_g) == 1
        for i in range(q + 1):
            for j in range(q + 1):
                t3 = x**(q-i) * y**i * z**(q-j) * w**j
                kq = 4*f**q + 2*(t3 - g**q)
                if gcd(kq, 7*11*239*used_g*hq) == 1:
                    used_g *= hq
                    used_f *= kq
                    yield q, i, j
                    break
            else:
                continue
            break


if __name__ == "__main__":
    chosen = list(check())
    assert len(chosen) >= 3
    print("cross-coprime examples (q,i,j)", chosen)
