"""Exact separating inequalities for partial packs with at most four vertices per side."""
import sys
from pathlib import Path

import numpy as np


# Dot each row with (B3,3*B4,6*B5,10*B6,15*B7) at the twelve-vertex boundary.
NORMALS = (
    (0, -150, 519, -3617, 55649),
    (0, -2952, 9006, -49440, 550367),
    (0, -4348, 8974, -30769, 161821),
    (-1548, 1172, -2600, 10977, -89625),
    (0, 0, -60, 588, -10159),
    (-13200, 14960, -95300, 760756, -12116713),
    (-1200, 1360, -4960, 30827, -407211),
    (-21826, 5094, 2350, -51200, 739125),
    (-180, 172, -472, 2415, -26199),
)


def main(file):
    data = np.fromfile(file, dtype=np.intc).reshape(-1, 8)
    assert np.array_equal(np.bincount(data[:, 0], minlength=10)[2:],
                          [2, 6, 16, 60, 336, 3192, 55040, 1723824])
    # Include the isolated mark. Order-two rows already have its profile.
    cut = data[(data[:, 1] <= 4) & (data[:, 0] - 1 - data[:, 1] <= 4)]
    profiles = cut[:, 3:].astype(np.int64)
    assert len(profiles) == 503044
    for normal in NORMALS:
        assert int(profiles.sum(axis=1).max())*max(map(abs,normal)) < 2**63
        assert int((profiles @ normal).max()) == 0
    print(f"{len(NORMALS)} inequalities on {len(profiles)} marked representatives")


if __name__ == "__main__":
    main(Path(sys.argv[1]))
