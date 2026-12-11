"""Compute the maximal autonomous factor of each chess-frame mask on 65 sites."""
from itertools import combinations

from rule90_clock import basis, line_masks, strobe


def null_words(rows):
    pivots = basis(rows)
    solutions = []
    for i in range(64):
        if i in pivots:
            continue
        w = 1 << i
        for k in sorted(pivots):
            if (pivots[k] & w).bit_count() % 2:
                w ^= 1 << k
        solutions.append(w | ((w.bit_count() % 2) << 64))
    return solutions


def power(word, exponent):
    for _ in range(exponent):
        word = strobe(word, 8)
    return word


def dimensions(frames, times):
    seeds = null_words([row for t in times for row in frames[t]])
    closure = [power(w,k) for w in seeds for k in range(9)]
    short = [w ^ power(w,3) ^ power(w,6) for w in closure]
    r, s = len(basis(short)), len(basis(w^v for w,v in zip(closure,short)))
    assert r % 2 == 0 and s % 6 == 0
    assert r+s == len(basis(closure))
    return 64-len(seeds), (16-r)//2, (48-s)//6


def main():
    from pentad_automata import multiply, polynomial_gcd, remainder
    stencil = sum(1 << (k%65) for k in range(-7,8,2))
    ring = (1 << 65) | 1
    cube = remainder(multiply(stencil,multiply(stencil,stencil)),ring)
    assert polynomial_gcd(cube^1,ring) == multiply(0x1f,0x14e5) == 0x187c3
    frames = []
    data_mask = (1 << 64)-1
    rows = line_masks()
    for _ in range(9):
        frames.append([(w&data_mask)^(data_mask if w>>64 else 0) for w in rows])
        rows = [strobe(w,8) for w in rows]
    expected = {(0,):(39,0), (0,1):(55,1), (0,2):(61,6),
                (0,3):(63,7), (0,4):(63,7), (0,1,2):(63,7),
                (0,2,4):(63,7), (0,1,3):(64,8)}
    for times,(rank,r) in expected.items():
        dims = dimensions(frames,times)
        assert dims==(rank,r,r)
        print(times,'rank and two field ranks',dims)
    # All sets of at least four frames already recover everything. Check each
    # proper nonempty mask here as well to include every cyclic translate.
    for k in range(1,10):
        for times in combinations(range(9),k):
            rank,a,b = dimensions(frames,times)
            assert a == b == {39:0,55:1,61:6,63:7,64:8}[rank]


if __name__ == '__main__':
    main()
