"""Exact hostile controls for the anchored record and fixed prime wheels."""

from math import isqrt


def require(test):
    if not test:
        raise ValueError("failed exact check")


def build(m, p, ell, a):
    require(m >= 14 and m % 16 == 14 and p >= m + 2 and p & (p - 1) == 0 and ell >= 1)
    require(1 <= a <= p and a % 4 == 1)
    steps = [1] * (m - 1)
    steps += [1, -1, -1, 1] * ((p + a - m - 3) // 4)
    steps += [1, 1, -1, -1]
    for i in range(ell):
        steps += [2, -2, -2, 2] * (p // 4)
        final = i + 1 == ell
        steps += [-3, 3, 3, -3] * (p // 4 - 2 * final)
        if final:
            steps += [-3, 3, 3, 3, -3, -3, -3, 3]
    steps += [-4, 4, 4, -4] * ((p - (m + 2) // 4) // 4)
    steps += [-4] * ((m - 2) // 4) + [4, 0]
    gaps = [1]
    for step in steps:
        gaps.append(gaps[-1] + step)
    return gaps


def difference(row):
    return [abs(b - a) for a, b in zip(row, row[1:])]


def verify(m, p, ell, a):
    row = build(m, p, ell, a)
    n = (2 * ell + 2) * p + a + 1
    u = p + 2
    s = n - a
    require(len(row) == n + 1 and min(row) == 1 and max(row) == m + 6)
    require(row[-3:] == [2, 6, 6])
    current = longest = 0
    for x in row:
        current = current + 1 if x % 4 == 2 else 0
        longest = max(longest, current)
    require(current == longest == u)
    require(difference(row) == [1] * (p + a) + ([2] * p + [3] * p) * ell + [4] * p + [0])
    zeros = 0
    for h in range(n):
        require(row[0] <= 1)
        if h == u - 1:
            require(row == [0] * a + [1] * (len(row) - a - 1) + [4])
        if u <= h <= s:
            require(row[a-1:] == [1] + [0] * (len(row) - a - 1) + [3])
            require(row[0] == int((h - u) & (a - 1) == a - 1))
        if h == s:
            require(row == [1] * a + [3])
        if h >= u:
            zeros = 0 if row[0] else zeros + 1
            require(zeros < a)
        row = difference(row)
    require(row == [2])


def wheel(q):
    return ({i * (i + 1) % q for i in range(q)} |
            {(21 - i * i) % q for i in range(q)} |
            {x % q for x in (8, 26, 33, 45)})


def offsets(word):
    x = 0
    yield x
    for gap in word:
        x += 2 * gap
        yield x


def verify_mask(m,p,h):
    t=(4**h-1)//3
    r=2*t
    a=(r-2)*p+1
    n=(t+1)*p+a+1
    u=p+2
    s=n-a
    pulses = [(k-2)*p for k in range(2,r+t+1) if k>r or k&t]
    require(len(pulses) == r+t-2**h)
    steps=[1]*(m-1)+[1,-1,-1,1]*((p-m-2)//4)+[1,1,-1,-1]
    for i,(lft,rgt) in enumerate(zip(pulses,pulses[1:])):
        d=2 if i%2==0 else -3
        last = rgt == pulses[-1]
        steps += [d,-d,-d,d] * ((rgt-lft)//4-2*last)
        if last:
            steps += [-3,3,3,3,-3,-3,-3,3]
    steps += [-4,4,4,-4]*((p-(m+2)//4)//4)+[-4]*((m-2)//4)+[4,0]
    word = [1]
    for step in steps:
        word.append(word[-1]+step)
    require(len(word)==n+1)
    bit = [v%2 for v in word]
    zero = 0
    row = word
    for depth in range(n):
        require(row[0] <= 1)
        if depth == 2:
            require(row[-1] == 4 and [i for i,v in enumerate(row) if v==1] == pulses)
        if depth == u-1:
            require(row[a:-1] == [1]*(len(row)-a-1) and row[-1]==4)
        if depth == s:
            require(row==[1]*a+[3])
        if depth >= u:
            zero=0 if row[0] else zero+1
            require(zero<a)
        row=difference(row)
    require(row==[2])
    require(abs(sum((-1)**(x//2) for x in offsets(word))) >= n/3-4*p)
    for q in range(1,n//8):
        require(bit[:a-q] != bit[q:a])
    for prime in [3,5,7]:
        if m%prime==0:
            require({x%prime for x in offsets(word)}<=wheel(prime))


def main():
    for h in (2,3):
        for m,p in ((14,16),(30,32),(46,64)):
            verify_mask(m,p,h)
    print('six mask controls')
    tests = 0
    for m in range(14, 128, 16):
        for p in [16, 32, 64, 128]:
            if p >= m + 2:
                for ell in [1, 2, 5]:
                    for a in (1, 5, p - 3):
                        verify(m, p, ell, a)
                        tests += 1
    print("full integer triangles", tests)
    primes = [q for q in range(3, 1000, 2) if all(q % i for i in range(2, isqrt(q) + 1))]
    for q in primes:
        require(len(wheel(q)) < q)
    print("complete wheel supersets", len(primes))
    for q in primes[:12]:
        m = next(v for v in range(14, 16 * q + 1, 16) if v % q == 0)
        p = 1 << (m + 1).bit_length()
        word = build(m, p, 3, p - 3)
        require({x % q for x in offsets(word)} <= wheel(q))
    word = build(1470, 2048, 1, 5)
    for q in (3, 5, 7):
        require({x % q for x in offsets(word)} <= wheel(q))
    require(len({x % 11 for x in offsets(word)}) == 11)
    print("simultaneous 3, 5, 7 and full coverage modulo 11")


if __name__ == "__main__":
    main()
