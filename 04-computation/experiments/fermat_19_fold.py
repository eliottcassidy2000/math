"""Recover ten temporal coefficients via CRT intervals at F_5."""
p, q = 641, 6700417
P = p*q
J = 1 + 2**16
r = 11167360


def check(value):
    if not value:
        raise ArithmeticError("fold control failed")


def h(x):
    return ((x % P) - 1).bit_count() & 1


def chi(x):
    return roots[pow(x, (q-1)//6, q)]


def prefix_table():
    table = bytearray(q+1)
    x = 1
    for j in range(q-1):
        table[x+1] = 1 << (j % 6)
        x = x*5 % q
    check(x == 1 and table.count(0) == 2)
    for j in range(q):
        table[j+1] ^= table[j]
    check(table[q] == 0)
    return table


def column(a):
    result = 0
    for _ in range(32):
        start = (q+1)//2 - (a > p//2)
        shift = a*pinv % q
        result ^= prefix[(shift + start) % q] ^ prefix[shift]
        a = 2*a % p
    return result


def fold(row):
    return ''.join(str(int(x) ^ int(y)) for x, y in zip(row[:5], row[5:]))


if __name__ == '__main__':
    roots = {pow(5, j*((q-1)//6), q): j for j in range(6)}
    check(len(roots) == 6)
    check([chi(x) for x in (2, 3, p, J, 19)] == [0, 0, 0, 3, 3])
    pinv = pow(p, -1, q)
    qinv = pow(q, -1, p)
    prefix = prefix_table()
    cols = [column(pow(3, v, p)) for v in range(10)]
    for j in range(p-1):
        a = pow(3, j, p)
        check(column(a) == cols[j % 10])
        check((column(a).bit_count() & 1) == h(q*a) ^ h(q*(a*qinv % p)))
    blind = []
    for i in range(6):
        row = ''.join(str((x >> i) & 1) for x in cols)
        print(i, row, fold(row))
        if int(fold(row)) == 0:
            blind.append(i)
    check(blind == [3])
    e = next(i for i in range(p-1) if pow(3, i, p) == 19)
    shifted = ''.join(str((cols[(v+e) % 10] >> 3) & 1) for v in range(10))
    check(shifted == '0001000010')
    print('19: exponent, row', e, shifted)
    bins, x = [0]*10, 19
    for j in range(r):
        bins[j % 10] ^= h(x)
        x = (3*x) % P
    check(x == 19 and ''.join(map(str, bins)) == shifted)
    print('all 640 spatial columns and the direct fold at 19 agree')
