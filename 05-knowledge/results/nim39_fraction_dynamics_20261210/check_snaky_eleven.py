"""Count the sufficiently separated minimal Snaky types at total deadline eleven."""

from argparse import ArgumentParser
from itertools import combinations
from pathlib import Path

from check_snaky_eight import SNAKY, canonical, residual_board, win_two
from check_snaky_nine import forks


def read_catalogue(path):
    result = set()
    for line in path.read_text().splitlines():
        fields = line.split()
        if fields[:1] != ["W"]:
            continue
        point_set = []
        for word in fields[1:]:
            packed = int(word)
            column = (packed + 64) % 128 - 64
            point_set.append(((packed - column) // 128, column))
        result.add(canonical(point_set))
    return result


def of_size(shapes, size):
    return {s for s in shapes if len(s) == size}


def shadow(shapes):
    return {canonical(subset) for shape in shapes
            for subset in combinations(shape, len(shape) - 1)}


def main():
    parser = ArgumentParser(description=__doc__)
    parser.add_argument("three_turn", type=Path)
    parser.add_argument("four_turn", type=Path)
    parser.add_argument("six_turn", type=Path)
    args = parser.parse_args()
    b3, b4, b6 = [read_catalogue(p) for p in (args.three_turn, args.four_turn, args.six_turn)]
    assert [len(s) for s in (of_size(b3, 4), of_size(b3, 5), of_size(b4, 4), of_size(b6, 3))] == [2, 28, 7, 1]

    urgent1 = shadow([SNAKY])
    precedents = shadow(of_size(forks(), 6))
    b2_five = {s for s in precedents if win_two(residual_board(s, 2)[1])}
    assert (len(precedents), len(b2_five)) == (56, 6)
    m3_four = shadow(b2_five)
    urgent3 = m3_four - of_size(b3, 4)
    assert (len(m3_four), len(urgent3)) == (18, 16)

    m4_three = shadow(of_size(b3, 4))
    m4_four = {s for s in shadow(of_size(b3, 5)) if not shadow([s]) & m4_three}
    urgent4_four = m4_four - of_size(b4, 4)
    assert len(m4_three) == 4 and len(urgent4_four) == len(m4_four) == 21

    urgent5 = shadow(of_size(b4, 4))
    urgent7 = shadow(of_size(b6, 3))
    assert [len(s) for s in (urgent1, urgent5, urgent7)] == [6, 11, 2]
    pairs = {t: len(s) * (len(s) + 1) // 2
             for t, s in ((1, urgent1), (3, urgent3), (5, urgent5), (7, urgent7))}
    pairs[4] = len(m4_three) * len(urgent4_four)
    assert sorted(pairs.items()) == [(1, 21), (3, 136), (4, 84), (5, 66), (7, 3)]
    print("unordered component types by remaining turns", sorted(pairs.items()), "total", sum(pairs.values()))


if __name__ == "__main__":
    main()
