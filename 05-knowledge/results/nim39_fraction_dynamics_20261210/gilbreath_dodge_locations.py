"""Small independent probes for GILBREATH-DODGE-LOCATIONS.md."""
from math import isqrt


def prime(n):
    return n > 1 and all(n % i for i in range(2, isqrt(n) + 1))


def prime_dodges():
    q = [n for n in range(12275021747, 12275021834, 2) if prime(n)]
    rows = [[(b-a)//2 for a, b in zip(q, q[1:])]]
    while len(rows[-1]) > 1:
        r = rows[-1]
        rows.append([abs(a-b) for a, b in zip(r, r[1:])])
    assert ''.join(str(r[0]) for r in rows) == '11101101102'
    x = [0]
    for r in rows[-2::-1]:
        i = x[0]
        assert r[i] != r[i+1]
        x.insert(0, i + (r[i] < r[i+1]))
    moves = ''.join('L' if a > b else 'R' for a,b in zip(x, x[1:]))
    assert x[0] == 5 and moves == 'LRRLRLRRLL'
    assert [r[i] for r, i in zip(rows, x)] == [6,4] + [3]*7 + [2,2]
    for t, side in [(2,-1), (3,1)]:
        pair = [rows[t][x[t]+j*side] for j in (1,2)]
        assert pair == [3,0]
        # After the first reversal, repeating the move gives a tie.
        assert rows[t+2][x[t+2]+side] == rows[t+2][x[t+2]] == 3
        assert rows[t+2][x[t+2]-side] == 0
        assert moves[t] == moves[t+2] != moves[t+1]
        print(q[0], 'row', t, 'column', x[t], 'wing', pair, moves[t:t+3])


def cost(r, d):
    q = (r+d-1)//(2*d)
    m = q & (q-1)
    return 1 + (m & ~(m << 1)).bit_count()


def enlargement():
    tests = 0
    b = 4096
    for a in range(1, 9):
        d = 1 << a
        for c in range(a+1, 11):
            big = 1 << c
            for r in range(b):
                rr = (r-d//2) % b
                assert cost(rr, big) <= cost(r,d) + 3
                for delta in (-d//2, d-1+d//2):
                    assert (r+delta-rr) % b < big
                tests += 1
    print('box tests', tests)


if __name__ == '__main__':
    prime_dodges()
    enlargement()
