"""The two 13-hit pairs. Use prime and order data in fermat_two_thirteens.py."""
from collections import Counter


def check(n, q, d, omega):
    k = 1 << n
    if not (pow(omega, d, q) == 1 and omega != 1):
        raise AssertionError()
    if not ((q-1) % (4*d) == 0):
        raise AssertionError()

    def bit(a):
        return (1, q-1).index(pow(a, (q-1)//2, q))

    powers = [pow(omega, j, q) for j in range(d)]
    offsets = [0] * d
    for j in range(2, k-1):
        a = 1 + (1 << j)
        offsets[powers.index(pow(a, (q-1)//d, q))] += 1
    if not ([i for i, w in enumerate(offsets) if w % 2] == [n-5]):
        raise AssertionError()
    if not (offsets[n-5] == 13):
        raise AssertionError()
    delta = [bit((q-1)//d)] + [bit(1-x) for x in powers[1:]]
    extras = [i for i, b in enumerate(delta) if b]
    if not (extras == ([] if n == 5 else [3, 4])):
        raise AssertionError()

    # One bit per cycle. x = 2*j + s has d-phase j and binary sign s.
    def pair(j):
        return 3 << (2*(j % d))

    odd = pair(n-5)
    fixed_counts = Counter()
    for orientation in range(2*d):
        # The image of each individual indicator.
        images = []
        for x in range(2*d):
            j = (orientation//2 - x//2) % d
            image = 1 << (2*j + ((orientation ^ x) & 1))
            for u in extras:
                image ^= pair(j+u)
            if not (image.bit_count() == (1 if n == 5 else 5)):
                raise AssertionError()
            images.append(image)
        # Gray-code enumeration of all 2^(2*d) binary observers.
        observer = transformed = 0
        for t in range(1, 1 << (2*d)):
            change = t & -t
            observer ^= change
            transformed ^= images[change.bit_length()-1]
            if observer == transformed and (observer & odd).bit_count() == 1:
                fixed_counts[observer.bit_count()] += 1
    if not (min(fixed_counts) == (1 if n == 5 else 3)):
        raise AssertionError()
    print(f"F{n}: pair totals {offsets}, extra phases {extras}, "
          f"minimum {min(fixed_counts)}, attaining oriented words "
          f"{fixed_counts[min(fixed_counts)]}")


if __name__ == '__main__':
    check(5, 6700417, 3, 660974)
    check(6, 274177, 7, 2009)
