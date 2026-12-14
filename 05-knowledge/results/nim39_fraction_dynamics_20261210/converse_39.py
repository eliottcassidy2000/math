"""Index 39 line probes by actual path orbits, then forget direction."""
from collections import Counter
from itertools import combinations
from knight_rank_seven import flag, rank
from chanpak_sixty_one import orbit_flags


def main():
    conv = orbit_flags()
    fixed = Counter(n for (n, i), other in conv.items() if (n, i) == other)
    print("fixed path orbits by runs", sorted(fixed.items()))
    assert fixed == {3: 1, 5: 2, 7: 4, 9: 4}
    for k in range(1, 9):
        u, board = 1, []
        for _ in range(8):
            board.extend(u << j for j in range(8))
            for _ in range(k):
                u ^= u << 1
        v = flag(board, indexed=True)
        assert set(v) == set(conv)
        fold = [v[i] if i == j else v[i] ^ v[j] for i, j in conv.items() if i <= j]
        print("spacing, marked rank, converse rank", k, rank(v.values()), rank(fold))
        if k == 7:
            assert len(fold) == rank(fold) == 25
            eq = [{(9, 0), (6, 6)}, {(7, 0), (5, 0)} | {(6, i) for i in range(7)}]
            for row in eq:
                a = 0
                for i in row:
                    a ^= v[i]
                assert not a
            assert sum(rank(v[j] for j in v if j not in loss) == 37
                       for loss in combinations(v, 2)) == 17
            print("both equations under reversal", [sorted(conv[i] for i in row) for row in eq])


if __name__ == "__main__":
    main()
