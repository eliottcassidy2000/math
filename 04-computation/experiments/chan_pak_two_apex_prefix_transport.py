"""All-word two-apex gains, plus independent path and negative controls."""

def edge(u, v, m, n):
    if u > v:
        return not edge(v, u, m, n)
    return not m >> u * (n - 1) - u * (u - 1) // 2 + v - u - 1 & 1

def stats(n, m):
    from collections import Counter
    h = [Counter() for s in range(1 << n)]
    h[0][-1, -1] = 1
    for (s, z) in enumerate(h):
        for j in range(n):
            if s >> j & 1:
                continue
            for ((a, b), c) in z.items():
                if b == -1 or edge(b, j, m, n):
                    h[s | 1 << j][j if a < 0 else a, j] += c
    N = (1 << n) - 1
    hist = Counter()
    for x in range(N + 1):
        y = N ^ x
        while True:
            for ((a, b), c) in h[x].items():
                for ((i, j), d) in h[y].items():
                    for ((p, q), e) in h[N ^ x ^ y].items():
                        hist[b, i, j, p] += c * d * e
            if y == 0:
                break
            y = y - 1 & (N ^ x)
    return list(hist.items())

def resp(st, a, b):
    x = [0] * 12
    for ((u, i, j, p), c) in st:
        if i >= 0 and (not a >> i & 1):
            continue
        if p >= 0 and (not b >> p & 1):
            continue
        t = 6 * int(u >= 0 and a >> u & 1)
        if j >= 0:
            t += 2 + 2 * (b >> j & 1)
        t += int(p >= 0)
        x[t] += c
    return tuple(x)

def tick(d, c):
    x = [0] * 12
    (a, b) = (c >> 1, c & 1)
    for (i, v) in enumerate(d):
        if not v:
            continue
        x[6 * a + i % 6] += v
        if i % 6 >= 2 or a:
            x[i // 6 * 6 + 2 * (b + 1) + i % 2] += v
        if i % 2 or b:
            x[i | 1] += v
    return tuple(x)

def ext(d, c):
    return tick(d[:12], c) + tick(d[12:], (c >> 1) + 2 * (c & 1))

def total(d):
    return sum(d[:4]) + sum(d[14:16])

def init():
    return tuple([1] + [0] * 11) * 2

def check(ok):
    if not ok:
        raise ArithmeticError('two-apex certificate failed')

def direct(a, b, word):
    n = 7 + len(word)
    masks = [0] * (n + 2)
    for i in range(n):
        for j in range(i + 1, n):
            if j >= 7 or edge(i, j, 85298, 7):
                masks[i] |= 1 << j
            else:
                masks[j] |= 1 << i
        for (p, c) in enumerate((a, b)):
            wins = c >> i & 1 if i < 7 else word[i - 7] >> 1 - p & 1
            if wins:
                masks[n + p] |= 1 << i
            else:
                masks[i] |= 1 << n + p
    masks[n] = 1 << n + 1 | masks[n]
    dp = [[0] * (n + 2) for _ in range(1 << n + 2)]
    for i in range(n + 2):
        dp[1 << i][i] = 1
    for (s, d) in enumerate(dp):
        for (i, num) in enumerate(d):
            if num:
                q = masks[i] & ~s
                while q:
                    bit = q & -q
                    dp[s | bit][bit.bit_length() - 1] += num
                    q -= bit
    return sum(dp[-1])

def run():
    from itertools import product
    st = stats(7, 85298)
    outs = [{j for j in range(7) if i != j and edge(i, j, 85298, 7)} for i in range(7)]
    check(all((len(a) == 3 for a in outs)))
    check(all((len(a & b) == 1 for (i, a) in enumerate(outs) for b in outs[i + 1:])))
    for (b, c, lower, gap, diff) in ((116, 114, 11865, 6, [47, -31, -31, 15, -41, 25, 25, -9]), (11, 13, 7803, 12, [6, -22, 10, 6] * 2)):

        def state(a, b):
            return resp(st, a, b) + resp(st, b, a)
        (low, high) = (state(11, b), state(13, c))
        check(total(ext(high, 1)) - total(ext(low, 1)) != gap)
        (x, y) = (ext(low, 0), ext(high, 0))
        check(total(x) == lower and total(y) == lower + gap)
        check(all((v % 3 == 0 for v in y)))
        positions = (3, 5, 9, 11, 15, 17, 21, 23)
        expected = dict(zip(positions, diff))
        check(all((y[i] - x[i] == expected.get(i, 0) for i in range(24))))
        for n in range(6):
            for w in product(range(4), repeat=n):
                (s, t) = (x, y)
                for d in w:
                    (s, t) = (ext(s, d), ext(t, d))
                check(total(t) - total(s) == gap)
                if n < 2:
                    check(total(s) == direct(11, b, (0,) + w))
                    check(total(t) == direct(13, c, (0,) + w))
        print(lower, lower + gap, diff)
    print('two transport certificates passed')
if __name__ == '__main__':
    run()
