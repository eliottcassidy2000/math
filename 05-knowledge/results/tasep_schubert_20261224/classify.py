"""Decide multiplicity-freeness in Defant 6.2, e.g. python3 -B classify.py 1 4 2 3 7 5 6 8."""
from pathlib import Path
import argparse

from diamond import coefficients, contains, two_returns, valid


def encode(state):
    state = tuple(state)
    if len(state) < 2 or sorted(state) != list(range(1, len(state)+1)):
        raise ValueError("Expected a permutation of 1 through n with n at least 2")
    j = state.index(1)
    w = state[j:]+state[:j]
    pos = {x: i for i, x in enumerate(w)}
    block = {1: 0}
    for x in range(2, len(w)+1):
        block[x] = block[x-1] + (pos[x] < pos[x-1])
    L = block[len(w)]
    return L, "".join(str(block[x]) for x in w) if L == 2 else None


def seeds():
    """Only use the finite list for positive containment certificates."""
    lines = Path(__file__).with_name("diamond.out").read_text().splitlines()
    return [x for line in lines if line.startswith("  minimal words")
            for x in line.split()[2:]]


def classify(state):
    L, word = encode(state)
    if L <= 1:
        return True, f"{L} inverse descent(s) after rotation"
    if L >= 3:
        return False, f"{L} inverse descents force a coefficient of at least {L-1}"
    assert valid(word)
    r = word.count("2")
    if r == 1:
        return True, f"{word} has one returned letter"
    if not contains(word, "0022"):
        return True, f"{word} avoids 0022"
    if r == 2 and not two_returns(word):
        return True, f"{word} avoids all six two-return obstructions"
    for v in seeds():
        if contains(word, v):
            return False, f"{word} contains the forbidden subsequence {v}"
    # Absence from the list is not a certificate of multiplicity-freeness.
    for (B, D), c in coefficients(word):
        if c > 1:
            return False, f"{word} has {c} paths from {B} to {D}"
    return True, f"{word} has no diamond"


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("state", type=int, nargs="+")
    args = parser.parse_args()
    try:
        good, reason = classify(args.state)
    except ValueError as exc:
        parser.error(str(exc))
    print("Multiplicity-free" if good else "Repeated coefficient")
    print(reason)
