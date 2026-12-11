"""Count true affine edit classes and compare the finite endpoint entropies."""
from collections import Counter
from math import log2
from edit_mass import prefix


def replay(h):
    n = 1 << h
    classes = Counter()
    endpoints = Counter()
    for a in range(n):
        word, t = prefix(a, h)
        g = word.bit_count()
        classes[g, t] += 1
        if h <= 10:
            other, t1 = prefix(a+n, h)
            assert word == other and t1-t == 3**g
            endpoints[t, t1] += 1
    if endpoints:
        assert sorted(classes.values()) == sorted(endpoints.values())
    conditional = sum(v*log2(v) for v in classes.values()) / n
    print(f'h={h} classes={len(classes)} max={max(classes.values())} '
          f'mean_log_size={conditional:.6f} endpoint_entropy={h-conditional:.6f}')


if __name__ == '__main__':
    for h in (5, 8, 10, 12, 16, 18):
        replay(h)
