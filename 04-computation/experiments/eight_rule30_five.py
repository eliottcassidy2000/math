"""Exact Rule 30 cone tests on collision runs."""
from itertools import product


def check(test):
    if not test:
        raise ArithmeticError('certificate failed')


def cones(n):
    # Sites 1-n through n+3 suffice for c,r and all n product tests.
    hit, pairs = 0, set()
    for word in product((0,1), repeat=2*n+3):
        row = dict(enumerate(word, 1-n))
        left, right = 1-n, n+3
        history = []
        for _ in range(n):
            left += 1
            right -= 1
            nxt = {i:row[i-1]^(row[i]|row[i+1]) for i in range(left,right+1)}
            if not ((row[1]&row[2]) ^ (nxt[2]&nxt[3])):
                break
            history.append(2*row[0]+row[1])
            row = nxt
        else:
            hit += 1
            pairs.add(tuple(history))
    print(n,hit,sorted(pairs))
    return pairs


if __name__ == '__main__':
    check({w[2] for w in cones(4)} == {1})
    check(cones(5) == {(3,2,1,1,1),(3,2,1,1,3)})
    check(not cones(6))
