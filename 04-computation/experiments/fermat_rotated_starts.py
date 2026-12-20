"""Single-block bounds on every rotation and both Collatz branches."""
from math import prod

from fermat_nim_blocks import budget
from fermat_adjacent_marks import DIVISORS, certify, word_at


def check(ok):
    if not ok:
        raise ArithmeticError("rotation bound")


def run():
    for n in range(5, 10):
        k = 1 << n
        P = (1 << k)+1
        ps = DIVISORS[n]+[P//prod(DIVISORS[n])]
        check(prod(ps) == P and len(ps) == len(set(ps)))
        for p in ps:
            certify(p)
        data = [(p, 1) for p in ps]
        joint = word_at(1, data, k) | word_at(27, data, k)
        members = {v for y in joint if y+1 in joint for v in (y, y+1)}
        least, pair = P, P
        for h in joint-{1}:
            x = h
            for _ in range(k):  # The other half of the orbit just negates.
                L = min(x, P-x)
                least = min(least, L)
                if h in members:
                    pair = min(pair, L)
                x = 2*x % P
            check(x == P-h)
        check(least >= 1 << (k//6-1) and pair >= 1 << (k//3))
        print(n, "min bits", least.bit_length(), pair.bit_length())
    k = 1 << 33
    for B in (k//6-1, k//3):
        limit = 5*(B-5)//8
        check(5*5+8*limit <= 5*B and 3**5 < 2**8 and 28 < 32)
        print("33 exponent, steps", B, limit)
    for d, R, j in [(4, 6, 7), (2, 1, 12)]:
        J = budget(33, d, j+1)[1]
        check(28*3**j+R < 1 << J)
        print("degree, arbitrary triplings, budget", d, j, J)
    for seed in (1, 27):
        x, steps, peak = seed, 0, seed
        while x != 1:
            x = 3*x+1 if x % 2 else x//2
            steps += 1
            peak = max(x, peak)
        print("seed, steps to 1, peak", seed, steps, peak)
        check(peak < 1 << 14)


if __name__ == "__main__":
    run()
