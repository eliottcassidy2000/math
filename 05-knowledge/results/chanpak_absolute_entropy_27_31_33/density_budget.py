"""Read tail_targets.py --emit on stdin. All coverage exclusions use integer bounds."""
from collections import defaultdict
from itertools import groupby, islice
from math import gcd, log1p
import sys

SCALE = 10**9


def ceiling(n, d):
    return (n+d-1)//d


def roots(alpha, rows):
    """Rows are (linear coefficient, base, parity coefficient) at fixed alpha."""
    rows = set(rows)
    limit = max(r[0] for r in rows)
    descendants = set()
    for beta, base, parity in sorted(rows):
        if (beta, base, parity) in descendants:
            continue
        yield beta, base, parity
        pending = [(beta, base, parity)]
        while pending:
            b, x, c = pending.pop()
            for node in ((2*b+alpha, x, alpha), (2*b, x+b+c, 0)):
                if node[0] <= limit and node not in descendants:
                    descendants.add(node)
                    pending.append(node)


class Budget:
    def __init__(self):
        self.original = self.kept = 0
        self.mass = 0.0
        self.upper = self.mod_six_upper = self.uniform_lower = 0
        self.tight_upper = 0

    def add(self, a, rows, tight=False):
        rows = set(rows)
        self.original += len(rows)
        for beta, base, parity in roots(a, rows):
            self.kept += 1
            self.mass += 2*log1p(a/beta)/a
            self.upper += ceiling(2*SCALE, beta)
            if gcd(a, beta) == 1:
                self.uniform_lower += (2*SCALE)//(beta+a)
            g = gcd(3, gcd(a, beta))
            if (base-5) % g == 0:
                self.mod_six_upper += ceiling(2*g*SCALE, 2*beta+a)
            if (base+parity-5) % g == 0:
                self.mod_six_upper += ceiling(2*g*SCALE, 2*beta)
            if tight:
                # Left Riemann sum for twice the integral on [0,1].
                parts = 256
                self.tight_upper += sum(ceiling(2*SCALE, parts*beta+j*a)
                                        for j in range(parts))


def main():
    nk, ns = map(int, sys.stdin.readline().split())
    kernels = [tuple(map(int, row.split())) for row in islice(sys.stdin, nk)]
    records = []
    for i, row in enumerate(sys.stdin, 1):
        h, response, starts, deleted, covers, marked, ends, _strong = map(int, row.split())
        for kh, kr, endpoint, diff in kernels:
            a = kh*deleted
            beta = kh*marked + kr*covers
            base = kh*h + kr*response - endpoint*starts
            parity = kh*(deleted-ends)
            assert a % 2 == base % 2 == 1 and beta > 0 and (beta+parity) % 2 == 0
            records.append((a, beta, base, parity, diff*starts))
    assert i == ns
    records.sort()
    by_loss = defaultdict(Budget)
    whole = Budget()
    for a, group in groupby(records, key=lambda r: r[0]):
        grouped = defaultdict(list)
        all_rows = set()
        for _, beta, base, parity, loss in group:
            item = beta, base, parity
            grouped[loss].append(item)
            all_rows.add(item)
        whole.add(a, all_rows)
        for loss, rows in grouped.items():
            by_loss[loss].add(a, rows, tight=loss == 2)

    exceptions = [loss for loss, b in sorted(by_loss.items()) if b.upper >= SCALE]
    print(f"{nk} kernels, {ns} seeds, {len(records)} records; {len(by_loss)} fixed losses")
    print(f"full bank: {whole.original} distinct, {whole.kept} retained, "
          f"{whole.mass:.8f} representations per odd; "
          f"uniform residue lower bound {whole.uniform_lower/SCALE:.9f}")
    print(f"losses exceeding the crude global upper bound of one: {exceptions}")
    for loss in sorted({2, *exceptions}):
        b = by_loss[loss]
        print(f"loss {loss}: {b.original} distinct, {b.kept} retained, "
              f"mass {b.mass:.8f}, upper {b.upper/SCALE:.9f}, "
              f"upper on 5 mod 6: {b.mod_six_upper/SCALE:.9f}")
    gap_two = by_loss[2]
    print(f"loss 2 refined global upper: {gap_two.tight_upper/SCALE:.9f}")
    assert (nk, ns) == (26, 52570) and exceptions == [18]
    assert all(min(b.upper, b.mod_six_upper) < SCALE for b in by_loss.values())
    assert whole.uniform_lower > 13*SCALE and gap_two.tight_upper < 562*SCALE//1000


if __name__ == "__main__":
    main()
