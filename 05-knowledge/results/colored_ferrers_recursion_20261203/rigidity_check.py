"""Exact circular-period checks for unimodular phase brackets."""
from math import gcd, isqrt


def order(bits):
    n = len(bits)
    for period in range(1, n + 1):
        if n % period == 0 and bits[period:] + bits[:period] == bits:
            return n // period
    raise AssertionError("the entire cycle is a period")


def branches(n, u, v):
    address = 0
    seen = set()
    word = []
    for _ in range(n):
        assert address not in seen
        seen.add(address)
        if address < n-u:
            branch, increment = 0, u
        elif address < v:
            branch, increment = 1, u-v
        else:
            branch, increment = 2, -v
        word.append(branch)
        address += increment
    assert address == 0
    return word


def check_markings():
    for n in range(3, 61):
        for u in range(1, n):
            for v in range(n-u, n):
                if gcd(u, v) != 1:
                    continue
                word = branches(n, u, v)
                for marked in (0, 1, 2):
                    bits = [branch == marked for branch in word]
                    expected = (u if marked == 0 and n % u == 0 else
                                v if marked == 2 and n % v == 0 else 1)
                    if len(set(bits)) == 1:
                        expected = n
                    assert order(bits) == expected, (n, u, v, marked)


def check_golden(limit):
    fib_sizes = set()
    a, b = 2, 3
    while b <= limit:
        if b % 2:
            fib_sizes.add(b)
        a, b = b, a + b
    m, u, k, v = 0, 1, 1, 1
    for n in range(3, limit + 1):
        while u + v < n:
            num, den = m+k, u+v
            # num/den < 3-sqrt(5); 3*den-num is positive here.
            if (3*den-num)**2 > 5*den*den:
                m, u = num, den
            else:
                k, v = num, den
        assert u*k - v*m == 1 and max(u, v) < n <= u+v
        if m % 2 == 0:
            assert v < u and n % u
        elif k % 2 == 0:
            assert u < v and n % v
        assert (n == u+v and m % 2 == k % 2 == 1) == (n in fib_sizes)


def check_other_slopes():
    for numerator in range(1, 101):
        top, bottom = numerator, 101
        previous_num, current_num = 1, 0
        previous_den, current_den = 0, 1
        predicted = {}
        while top:
            digit, remainder = divmod(bottom, top)
            if current_num > 0 and current_num % 2 == 0:
                for s in range(1, digit + 1):
                    predicted[(s+1)*current_den] = current_den
            previous_num, current_num = current_num, previous_num + digit*current_num
            previous_den, current_den = current_den, previous_den + digit*current_den
            bottom, top = top, remainder
        m, u, k, v = 0, 1, 1, 1
        for n in range(3, 61):
            while u+v < n:
                if (m+k)*101 < (u+v)*numerator:
                    m, u = m+k, u+v
                else:
                    k, v = m+k, u+v
            parity = (m % 2, (m-k) % 2, k % 2)
            actual = order([parity[b] for b in branches(n, u, v)])
            assert (actual if 1 < actual < n else 1) == predicted.get(n, 1)


def hostile_phase():
    def arc(i, j):
        if i > j:
            return not arc(j, i)
        d = j-i
        # Floor of d*(sqrt(2)-1) determines the sheet.
        return (isqrt(2*d*d) - d) % 2 == 0

    def shift(i):
        return 5*(i // 5) + (i+3) % 5

    word = branches(10, 5, 7)
    assert order([branch == 0 for branch in word]) == 5
    for i in range(10):
        for j in range(i+1, 10):
            assert arc(i, j) == arc(shift(i), shift(j))


if __name__ == "__main__":
    check_markings()
    check_golden(4096)
    check_other_slopes()
    hostile_phase()
    print("Every three-interval indicator through size 60 and golden brackets through 4096 agree.")
    print("Alternative irrational slope has exact rotation order 5 on 10 vertices.")
