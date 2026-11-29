"""Riemann–Roch relations on y^2+y=x^11 in F2[z]/Phi_11(z)."""
from itertools import product

MODULUS = (1 << 11) - 1
ORDER = 1023


def raw_mul(a, b):
    result = 0
    while b:
        if b & 1:
            result ^= a
        a <<= 1
        if a & 1024:
            a ^= MODULUS
        b >>= 1
    return result


def field_tables():
    for g in range(2, 1024):
        powers = [1]
        x = g
        while x != 1:
            powers.append(x)
            x = raw_mul(x, g)
        if len(powers) == ORDER:
            logs = [-1] * (ORDER + 1)
            for j, value in enumerate(powers):
                logs[value] = j
            return logs, powers + powers
    raise ArithmeticError('No field generator')


LOG, EXP = field_tables()


def mul(a,b):
    return EXP[LOG[a]+LOG[b]] if a and b else 0


def power(a,k):
    if not k:
        return 1
    return EXP[(k*LOG[a]) % ORDER] if a else 0


def plus(items):
    total = 0
    for a in items:
        total ^= a
    return total


def germs(x, y, mult, degree):
    """Columns of the evaluation of L(degree*infinity) at a point to order mult."""
    def xmonomial(exponent):
        return [power(x,exponent-k) if (k & exponent) == k else 0 for k in range(mult)]

    ylocal = xmonomial(11)
    ylocal[0] = y
    for k in range(2,mult,2):
        ylocal[k] ^= power(ylocal[k//2],2)
    columns = [xmonomial(i) for i in range(degree//2+1)]
    for i in range((degree-11)//2+1):
        p = xmonomial(i)
        columns.append([plus(mul(ylocal[j],p[k-j]) for j in range(k+1))
                        for k in range(mult)])
    return zip(*columns)


def nullity(rows):
    rows = [list(row) for row in rows]
    n = len(rows[0]); rank = 0
    for j in range(n):
        k = next((k for k in range(rank,len(rows)) if rows[k][j]),None)
        if k is None:
            continue
        rows[rank],rows[k] = rows[k],rows[rank]
        pivot = rows[rank]
        for r in rows[rank+1:]:
            if not r[j]:
                continue
            scale = mul(r[j],power(pivot[j], -1))
            for c in range(j,n):
                r[c] ^= mul(scale,pivot[c])
        rank += 1
    return n-rank


def relation(points, coefficients):
    degree = sum(map(abs,coefficients))
    if not degree:
        return True
    matrix = []
    for (x,y),a in zip(points,coefficients):
        if a:
            matrix.extend(germs(x,y ^ int(a<0),abs(a),degree))
    return nullity(matrix) != 0


def orbit(z):
    x = z ^ power(z,-1)
    inverse_pair_ordinate = mul(z,power(x,-1))
    target = power(x,11) ^ power(x,-2)
    correction = 0b11100
    w = plus(power(x,i) for i in (2,3,4))
    assert power(w,2)^w == target
    y = inverse_pair_ordinate ^ w
    assert power(y,2)^y == power(x,11)
    points = [(power(x,2**j),power(y,2**j)) for j in range(5)]
    assert power(x,32)==x and power(y,32)==y^1
    return correction,points


def signed_class(a,p):
    return (a+p//2)%p-p//2


def character_support(points, sign):
    """Residue-prime characters present in the cyclic Frobenius span."""
    roots = []
    for r in range(1, 11):
        if pow(r, 5, 11) == sign % 11:
            coefficients = [3*signed_class(pow(r,-j,11),11) for j in range(5)]
            if not relation(points, coefficients):
                roots.append(r)
    linear = not relation(points, [11 * sign**j for j in range(5)])
    quartic = not relation(points, [-11*sign, 11, 0, 0, 0])
    return tuple(roots), linear, quartic


def main():
    _, points = orbit(2)
    print('pair z to lifted point, followed by four squarings:', points)
    plus_roots = (1,3,4,5,9)
    minus_roots = (2,6,7,8,10)
    expected = {
        1: (-1, minus_roots, True, True),
        3: (1, (1,4,5,9), True, True),
        5: (-1, minus_roots, False, True),
        7: (1, (1,4,5,9), True, True),
        11: (1, plus_roots, True, True),
        15: (-1, minus_roots, True, True),
    }
    for mask, target in expected.items():
        x = plus(p[0] for i,p in enumerate(points) if mask >> i & 1)
        value = power(x,11)
        y = next(c for c in range(1024) if (power(c,2)^c) == value)
        conjugates = [(power(x,1<<j),power(y,1<<j)) for j in range(5)]
        assert len({a for a,_ in conjugates}) == 5
        sign = 1 if power(y,32) == y else -1
        assert (sign, *character_support(conjugates, sign)) == target
        print('mask, sign, 11-characters, linear/quartic at 3:', mask, *target)
    for x, expected_order in ((0,11),(1,33)):
        y = next(c for c in range(1024) if (power(c,2)^c) == x)
        order = next(k for k in (1,3,11,33) if relation([(x,y)],[k]))
        assert order == expected_order
        print('constant abscissa', x, 'point-class order', order)
    for mask in range(32):
        x = plus(p[0] for i,p in enumerate(points) if mask >> i & 1)
        def tr(a):
            return plus(power(a, 1<<j) for j in range(5))
        assert tr(power(x,11)) ^ tr(power(x^1,11)) == (1 ^ tr(power(x,3) ^ x))
    a = -1
    for m,target in zip((1,2,4,8,16),(1,2,4,72,16272)):
        q = 1 << m
        n = (q+1-a)//4
        assert 4*n == q+1-a and n == target
        print('torus order', q+1, 'nonsplit hyperelliptic pairs', n, 'of', q//2)
        a = a*a-2*q


if __name__=='__main__':
    main()
