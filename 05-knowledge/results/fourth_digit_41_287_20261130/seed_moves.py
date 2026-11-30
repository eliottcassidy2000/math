"""Verify the four-digit tree from the original labelled height-25 seed."""
from pathlib import Path
import sys

PREVIOUS = Path(__file__).resolve().parent.parent / "h25_children_f1_hecke_20261130"
sys.path.insert(0, str(PREVIOUS))
from children import TREE, flip, height, partial, require

# The new vertex beats the vertices selected by the mask.
EXTENSIONS = (
    ([(2, 8)], 992), ([(3, 9)], 508),
    ([(3, 4)], 940), ([(1, 4), (3, 7)], 1004),
    ([(2, 6)], 1022), ([(2, 4)], 748),
    ([(3, 4)], 1005), ([(3, 4)], 494),
)


PARTNER_WINS = (1760, 308, 252, 482, 120, 767, 1468, 938)


def add_vertex(board, wins):
    apex = 1 << len(board)
    return tuple(row if wins & (1 << i) else row | apex
                 for i, row in enumerate(board)) + (wins,)


def tree():
    boards = list(TREE)
    for d, (edits, wins) in enumerate(EXTENSIONS, 8):
        board = boards[d//2]
        for i, j in edits:
            board = flip(board, i, j)
        boards.append(add_vertex(board, wins))
    return boards


if __name__ == "__main__":
    for d, board in enumerate(tree()):
        observed = height(board)
        require(observed == 25+2*d, "binary child height")
        require(height(partial(d)) == observed, "oriented matrix height")
        defect = sum((r & ~b).bit_count() for r, b in zip(partial(d), board))
        if d >= 8:
            companion = add_vertex(board, PARTNER_WINS[d-8])
            require(height(companion) == 7*observed, "sevenfold induced extension")
        print(d, observed, defect)
    parent = TREE[4]
    y = 486
    require(height(add_vertex(parent, y)) == 231, "shared upper parent")
    for goal, edits, wins in [(41, [(2, 8)], 484), (43, [(2, 4), (3, 9)], 500)]:
        base = parent
        for i, j in edits:
            base = flip(base, i, j)
        child = add_vertex(base, wins)
        require(height(child) == goal, "shared fork child")
        require(height(add_vertex(child, y | (1 << len(parent)))) == 7*goal,
                "deleting the same labelled y commutes with both child moves")
    print("All eight sevenfold deletions and the shared 33/231 fork verified.")
