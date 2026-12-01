"""Expand an indexed prime into two tournaments related by one vertex insertion."""
from argparse import ArgumentParser
from array import array
from itertools import combinations
from math import factorial
from pathlib import Path

# Lexicographic upper triangle for the strong order-nine template.
TEMPLATE = "110111111111111110001111111111111110"
APEX_WINS = {0, 2, 4, 7, 8}
PORT = 7


def unpack(n, word):
    pairs = list(combinations(range(n), 2))
    assert len(word) == len(pairs) and set(word) <= {"0", "1"}
    return {(i,j) if bit == "1" else (j,i) for (i,j),bit in zip(pairs,word)}


def expand(n, word):
    old_arcs = unpack(9, TEMPLATE)
    old_arcs.update((9,i) if i in APEX_WINS else (i,9) for i in range(9))
    internal = unpack(n, word)
    # Replace the port in place. The inserted apex retains the last label.
    blocks = [(i,0) for i in range(PORT)] + [(PORT,j) for j in range(n)]
    blocks.extend([(8,0), (9,0)])
    child = [0]*len(blocks)
    for i,j in combinations(range(len(blocks)),2):
        a,k = blocks[i]
        b,l = blocks[j]
        forward = (k,l) in internal if a == b else (a,b) in old_arcs
        winner, loser = (i,j) if forward else (j,i)
        child[winner] |= 1 << loser
    apex_bit = 1 << (len(child)-1)
    parent = [r & (apex_bit-1) for r in child[:-1]]
    return parent, child


def direct_count(out):
    """Count all Hamilton paths by last site and used subset, independently of the port."""
    n = len(out)
    # The checked range is at most 18 vertices and 18! fits in a uint64.
    assert factorial(n) < (1 << 64)
    full = (1 << n)-1
    end = [array("Q", [0])*(full+1) for _ in range(n)]
    for v in range(n):
        end[v][1 << v] = 1
    for mask in range(1,full):
        current = mask
        while current:
            bit = current & -current
            current ^= bit
            v = bit.bit_length()-1
            ways = end[v][mask]
            if not ways:
                continue
            successors = out[v] & ~mask
            while successors:
                b = successors & -successors
                successors ^= b
                end[b.bit_length()-1][mask|b] += ways
    return sum(row[full] for row in end)


if __name__ == "__main__":
    parser = ArgumentParser(description=__doc__)
    parser.add_argument("prime", type=int)
    parser.add_argument("--verify", action="store_true", help="count paths in both actual tournaments")
    args = parser.parse_args()
    for row in Path(__file__).with_name("prime-witnesses.txt").read_text().splitlines():
        if row.startswith("#"):
            continue
        prime, n, word = row.split()
        if int(prime) == args.prime:
            parent, child = expand(int(n), "" if word == "-" else word)
            print("Parent outneighbor masks:", parent)
            print("Child outneighbor masks:", child)
            if args.verify:
                counts = (direct_count(parent), direct_count(child))
                assert counts == (args.prime, 7*args.prime)
                print("Hamiltonian paths:", *counts)
            break
    else:
        parser.exit(1, "Prime absent from the module-order-at-most-nine index.\n")
