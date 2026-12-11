"""Exact native plane and odd-direction slope bounds from repeated sections."""
from argparse import ArgumentParser
from collections import Counter
from fractions import Fraction
from functools import lru_cache


def child(section, bit):
    odd_count, endpoint = section
    lift = endpoint + bit * 3**odd_count
    if lift & 1:
        return odd_count + 1, (3 * lift + 1) // 2
    return odd_count, lift // 2


def append_bits(counts):
    children = Counter()
    for section, count in counts.items():
        children[child(section, 0)] += count
        children[child(section, 1)] += count
    return children


def layers(section, depth):
    even = Counter({child(section, 0): 1})
    odd = Counter({child(section, 1): 1})
    for width in range(1, depth + 1):
        assert sum(even.values()) == sum(odd.values()) == 1 << (width - 1)
        yield width, even, odd
        if width < depth:
            even, odd = append_bits(even), append_bits(odd)


@lru_cache(None)
def odd_numerator(section, depth):
    """Multiply the odd bound with total renewal width <= depth by 4**depth."""
    value = 4**depth
    for width, even, odd in layers(section, depth):
        for successor in even.keys() & odd.keys():
            value += (4 * even[successor] * odd[successor]
                      * odd_numerator(successor, depth - width))
    return value


def slope_bounds(depth):
    denominator = 4**depth
    total_once = total_renewed = 3 * denominator
    odd_once = odd_renewed = denominator
    for width, even, odd in layers((0, 0), depth):
        unit = 4**(depth - width)
        for section in even.keys() | odd.keys():
            n = even[section] + odd[section]
            if n < 2:
                continue
            renewal = odd_numerator(section, depth - width)
            total_weight = 3 * n * (n - 1)
            odd_weight = 4 * even[section] * odd[section]
            total_once += total_weight * unit
            total_renewed += total_weight * renewal
            odd_once += odd_weight * unit
            odd_renewed += odd_weight * renewal
    return [Fraction(x, denominator) for x in
            (total_once, odd_once, total_renewed, odd_renewed)]


if __name__ == '__main__':
    parser = ArgumentParser(description=__doc__)
    parser.add_argument('depth', nargs='*', type=int, default=[4, 10, 17, 19])
    for depth in parser.parse_args().depth:
        if depth < 0:
            parser.error('depth must be nonnegative')
        values = slope_bounds(depth)
        print(f'width {depth}')
        for label, x in zip(('total', 'odd', 'renewed total', 'renewed odd'), values):
            print(f'  {label:14} {x} = {float(x):.10f}')
