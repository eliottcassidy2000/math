"""Independent bit, residue and Gaussian checks for two-sided brackets."""
from itertools import groupby


def require(value):
    if not value:
        raise ArithmeticError("bracket check failed")


def ctr(y, P):
    r = y % P
    return r - P if 2*r > P else r


def heads(y, k, c=8):
    P, m = (1 << k)+1, k//2
    y %= P
    require(0 < y < P and 0 <= c < m)
    word = format(y-1, '0%db' % k)
    opp = word.translate(str.maketrans("01", "10"))
    bits = word+opp+word
    longest = max(sum(1 for _ in group) for _, group in groupby(bits))
    starts = {i for i in range(k) if bits[i] != bits[(i-1) % (2*k)]
              and bits[i:i+m-c] == bits[i]*(m-c)}
    values = {}
    z = ctr(y, P)
    for i in range(k):
        if z & 1 and abs(z) <= 1 << (m+c):
            values[i] = z
        z *= 2
        if 2*z > P:
            z -= P
        if 2*z < -P:
            z += P
    require(starts == values.keys() and bool(starts) == (longest >= m-c))
    return longest, values


def test_actual():
    for n in range(5, 13):
        k = 1 << n
        P, T = (1 << k)+1, k//16
        y = pow(3, (P-1)//(8*k), P)
        a = y*pow(3, -T, P) % P
        lengths = []
        for t in range(-T, T+1):
            if t == 0:
                require(a == y)
            longest, _ = heads(a, k)
            lengths.append(longest)
            a = 3*a % P
        print(n, max(lengths[:T]), lengths[T], max(lengths[T+1:]), k//2-8)


def controls(k):
    m = k//2
    P, X = (1 << k)+1, 1 << m
    require(2**(4*(k//40)+8) * 3**(k//4) < X and 3**17 < 2**27)
    for y in (1, 3, 9, 257*X-1):
        left = heads(y*pow(3, -1, P), k)[1]
        mid = heads(y, k)[1]
        right = heads(y*3, k)[1]
        require(left.keys() & right.keys() ==
                {i for i, z in mid.items() if z % 3 == 0 and 3*abs(z) <= 256*X})
    seen = set()
    for e in range(-4, 5):
        d = m+e
        for A in range(1, 64, 2):
            for B in range(-15, 16, 2):
                w, s = A*(1 << (k-d))+B, B*(1 << d)-A
                if w % 9 or abs(w) > 9*256*X or abs(s) > 256*X:
                    continue
                require(ctr(w << d, P) == s)
                E, D = 1 << max(-e, 0), 1 << max(e, 0)
                F, C = D*B, E*A
                require(D*w == F+C*X and A*P == (w << d)-s)
                require(F*F+C*C < X//8 and (F | C) & 1)
                U, V = F*F-C*C+2*F*C, 2*F*C-(F*F-C*C)
                require((U+V*X - (D*w)**2*(1-X)) % P == 0)
                require((U % 4 == 2 if e == 0 else U % 2 == 1) and V != 0)
                seen.add(e)
    require(len(seen) == 9)
    A = 1001
    B = next(b for b in range(1, 18, 2) if (A*X+b) % 9 == 0)
    w = A*X+B
    y = w//3
    require(heads(w//9, k)[1] == {0: w//9})
    require(heads(y, k)[1] == {})
    require(heads(3*y, k)[1] == {m: B*X-A})
    require(y*y % P not in {(s*((X+1) << j)) % P
                              for s in (1, -1) for j in range(k)})
    print("two-head control", k, A, B)


def small_squares():
    count = 0
    for n in (3, 4):
        k = 1 << n
        X = 1 << (k//2)
        P = X*X+1
        y = pow(3, (P-1)//(8*k), P)
        shapes = {(s*((X+1) << v)) % P for s in (-1, 1) for v in range(k)}
        require(y*y % P in shapes)
        for F in range(-6, 7):
            for C in range(-6, 7):
                for a in (1, 3, 5):
                    for b in (1, 3, 5):
                        if (F | C) & 1 and 8*max(a*a*(F*F+C*C), b*b) < X:
                            require(pow(a*(F+C*X)*pow(b, -1, P), 2, P) not in shapes)
                            count += 1
    print("small Gaussian tests", count)


if __name__ == '__main__':
    small_squares()
    for width in (4096, 8192):
        controls(width)
    test_actual()
