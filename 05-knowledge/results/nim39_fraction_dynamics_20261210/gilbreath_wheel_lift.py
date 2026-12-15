"""Two inverse rows for the common-five example, with a growing odd wheel."""
from math import gcd, prod
import numpy as np


def lift(j, M, p=None):
    assert j >= 4 and M >= 7 and M % 2
    p = p or 1 << (2*j).bit_length()
    assert p > 2*j and not (p & (p-1))
    T = p << j
    a = M+(-5*pow(4, -1, M)) % M
    c = (M+5)//2
    s = [T-(T >> i)+i for i in range(j)]
    w = [1]*T + [0]*(T-p+1)
    for i in s:
        w[T+i] = 5
    v = [c,c+1,c+2,c+1]*(T//4) + [c]
    u = [a,a+c,a-1,a+c+1]*(T//4) + [a]
    for i in range(T-p+2):
        h = v[-1]
        u.append(u[-1] + (-1 if (i%2) ^ (h == c-5) else 1)*h)
        if i <= T-p:
            v.append(2*c-5-h if w[T+i] else h)
    assert [abs(x-y) for x, y in zip(u, u[1:])] == v
    assert [abs(x-y) for x, y in zip(v, v[1:])] == w
    assert min(u) >= 1 and max(u) <= M*(j+5)
    assert sum(u) <= 10*M*T
    start = pow(2, -1, M)
    start += M*(start % 2 == 0)
    z = start
    labels = {2*z % M}
    for h in u:
        z += 2*h
        assert gcd(z, 2*M) == 1
        labels.add(2*z % M)
    assert labels == {1, (-4) % M, (-8) % M}
    m = [(p << i)-j-1+i for i in range(j+1)]
    return u, T, m, T+s[1]+2, a+M+c


def test(j, M, p=None):
    values, T, m, source, height = lift(j, M, p)
    D = T//4
    x = T-1-m[1]-D
    a = np.array(values, dtype=np.int64)
    origin = np.arange(len(a))
    payments = np.zeros_like(a)
    weight = np.zeros_like(a)
    date = np.zeros_like(a)
    for t in range(1, T+3+D):
        right = a[1:] > a[:-1]
        origin = np.where(right, origin[1:], origin[:-1])
        payments = np.where(right, payments[1:], payments[:-1]) + (np.minimum(a[1:], a[:-1]) > 0)
        paid = np.minimum(a[1:], a[:-1]) > 0
        weight = np.where(right, weight[1:], weight[:-1]) + paid*((t ^ (t << 1)).bit_count()//2)
        date = np.where(paid, t, np.where(right, date[1:], date[:-1]))
        a = np.abs(np.diff(a))
        if t == T+2:
            ids = np.array([T-1-d for d in m[1:j-1]])
            assert set(a[x:x+D+1]) == {1,4}
            assert np.array_equal(x+np.flatnonzero(a[x:x+D+1] == 4), ids[::-1])
            assert np.all(origin[ids] == source) and np.all(payments[ids] == 3)
            assert list(date[ids]) == [T-(T >> (j-i))+3 for i in range(1,j-1)]
            assert np.all(weight[ids] == 4)
        if T+2 < t < T+2+D:
            assert not np.all(a[x:x+D+1-(t-T-2)])
    assert (a[x], origin[x], payments[x]) == (3, source, 4)
    assert (weight[x], date[x]) == (6, T+3)
    assert values[source] == height
    return T, x, j-2, height, max(values)


if __name__ == "__main__":
    for j in range(4, 9):
        for M in (7,9,15,105,1155,15015):
            answer = test(j, M)
        print(j, M, answer)
    print("wider spacing", test(4, 105, 64))
    # A whole admissible pattern at each finite size, using arbitrary precision.
    for j in (4,5,6):
        p = 1 << (2*j).bit_length()
        size = 2*(p << j)-p+4
        W = prod(i for i in range(3, size+1, 2)
                 if all(i % q for q in range(3, int(i**0.5)+1, 2)))
        u, *_ = lift(j, W)
        assert len(u)+1 == size
        print("all-prime admissibility", j, size, W.bit_length())
