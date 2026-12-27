"""Unsigned Moore profile and signed shortcuts. Standard library only."""
from itertools import combinations
from random import Random


def require(test):
    if not test:
        raise ArithmeticError("profile check failed")


def graph(d):
    if d == 3:
        labels = list(combinations(range(5), 2))
        return [[int(set(i).isdisjoint(j)) for j in labels] for i in labels]
    require(d == 7)
    a = [[0] * 50 for _ in range(50)]

    def join(x, y):
        a[x][y] = a[y][x] = 1

    for j in range(5):
        for k in range(5):
            join(5*j+k, 5*j+(k+1) % 5)
            join(25+5*j+k, 25+5*j+(k+2) % 5)
            for i in range(5):
                join(5*j+k, 25+5*i+(k+i*j) % 5)
    return a


def profile(d, m):
    a = graph(d)
    n = d*d+1
    rng = Random(100*d+m)
    rows = list(range(n))
    rng.shuffle(rows)
    values = []
    for i in rows:
        offset, sign = rng.randrange(m), rng.choice((-1, 1))
        values.append([(offset+sign*(2*a[i][j]+int(i == j))) % m
                       for j in range(n)])
    for x, y in combinations(range(n), 2):
        diffs = [(row[x]-row[y]) % m for row in values]
        sizes = [min(t, m-t) for t in diffs]
        require(sizes.count(1) == 2 and sizes.count(2) == 2*(d-1))
        require(max(sizes) == 2)
    decoded = [None]*n
    for row in values:
        anchors = [x for x in range(n)
                   if all((row[y]-row[x]) % m in (1, m-1)
                          for y in range(n) if y != x)]
        require(len(anchors) == 1)
        x, = anchors
        k = [{0: 0, 1: 1, m-1: -1}[(t-row[x]) % m] for t in row]
        if sum(k) > 0:
            k = [-t for t in k]
        require(sum(k) == 2*d+1-n)
        decoded[x] = [int(t == 1) for t in k]
    require(decoded == a)


def shortcut(x, sign):
    return (3*x+sign)//2 if x % 2 else x//2


def test_parity(c, h, sign):
    x, y, radius, middle = c+h, c-h, h, c
    while middle % 2 == 0:
        require((x, y) == (middle+radius, middle-radius))
        middle = middle*(3 if radius % 2 else 1)//2
        radius = shortcut(radius, sign)
        x, y = shortcut(x, sign), shortcut(y, -sign)
    require((x, y) == (middle+radius, middle-radius))
    require((shortcut(x, sign)-shortcut(y, -sign)) % 2 == 1)


if __name__ == "__main__":
    for d in (3, 7):
        for m in (7, 8, 11, 17, 55, 57, 257):
            profile(d, m)
    print("All 14 scrambled Petersen and Hoffman-Singleton profiles decoded")
    count = 0
    for c in range(2, 513, 2):
        for h in range(1, c):
            for sign in (-1, 1):
                test_parity(c, h, sign)
                count += 1
    print(count, "signed pairs passed the exact parity split")
    require(225+3024*3250 == 3135**2)
    for j in range(2, 10):
        m = 2**(2**j)+1
        u = 2**(2**(j-1))
        require((225*(u*pow(15, -1, m))**2+1) % m == 0)
    print("Moore constants and Fermat rotations verified for indices 2 to 9")
