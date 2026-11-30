"""Read all eight ordinary path counts on the exact 142-site rooted/cycle cube."""
import sys
from pathlib import Path

from rooted_cube import PERFECT, TAIL, gate, select, starts

sys.path.insert(0, str(Path(__file__).resolve().parent.parent / 'chanpak_strong_receiver_collatz_20261129'))
from unroot import unrestricted


def ordinary(length, mask):
    return unrestricted(length, mask, tail_rows=TAIL, tail_port=3)


if __name__ == '__main__':
    for n in range(2, 6):
        for word in (7, 17, 47, 81 & ((1 << (n + len(TAIL))) - 1)):
            assert ordinary(n, word) == sum(starts(gate(n, word)))
    length, mask = select(PERFECT - 1)
    values = [ordinary(length, mask | (s << length)) for s in range(8)]
    differences = values[:]
    for i in range(3):
        for s in range(8):
            if s & (1 << i):
                differences[s] -= differences[s ^ (1 << i)]
    assert len(set(values)) == 8
    assert differences[-1] == 0
    assert all(differences[s] < 0 for s in (3, 5, 6))
    for s, (h, d) in enumerate(zip(values, differences)):
        print(s, h, d, flush=True)
