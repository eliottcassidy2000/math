"""Generational wedge closure on one labeled cyclic support."""
from math import comb

OGG = (2, 3, 5, 7, 11, 13, 17, 19, 23, 29, 31, 41, 47, 59, 71)


def compatible_steps(n):
    seen = set()
    step = 1
    while step not in seen:
        if step == 0 or (2 * step) % n == 0 or -step % n in seen:
            return None
        seen.add(step)
        step = -2 * step % n
    return seen


if __name__ == '__main__':
    successes = []
    for p in OGG:
        steps = compatible_steps(p)
        if steps is not None:
            assert steps == {x*x % p for x in range(1, p)}
            successes.append(p)
    assert successes == [3, 11, 19, 59]
    assert compatible_steps(56) is None and compatible_steps(35) is not None
    assert comb(57, 2) - 57*len(compatible_steps(57)) == 1083
    print('Ogg primes with consistent closure:', successes)
