"""Replay the one-row obstruction on actual consecutive primes."""
import numpy as np


def check(ok):
    if not ok:
        raise ArithmeticError("failed check")


def main():
    n = 1 << 20
    sieve = np.ones(17_000_001, dtype=bool)
    sieve[:2] = False
    for p in range(2, 4124):
        if sieve[p]:
            sieve[p*p::p] = False
    primes = np.flatnonzero(sieve)[1:n+2]
    check(len(primes) == n+1 and primes[0] == 3 and primes[-1] == 16290089)
    g = np.diff(primes)//2
    check(g.max() < 32768)
    g = g.astype(np.int16)
    w = g & 1
    for j in range(20):
        h = 1 << j
        x = w.reshape(-1, 2, h)
        x[:, 1] ^= x[:, 0]
    time = np.arange(n)
    last = np.maximum.accumulate(np.where(w, time, -1))
    # Longest 2 mod 4 gap run seen through each index, including the current gap.
    run = time - np.maximum.accumulate(np.where(g % 4 != 2, time, -1))
    upper = np.maximum.accumulate(run)
    schedule = np.minimum(last, upper)
    print("max core length", upper[-1])
    print("even endpoints", int(np.count_nonzero(w == 0)))
    print("R, eligible endpoints, records, markers, both")
    row = g
    totals = np.zeros(4, dtype=np.int64)
    for r in range(1, int(schedule[-1])+1):
        row = np.abs(np.diff(row))
        if r < 2:
            continue
        # Confirm each computed integer row against Pascal parity.
        expected = np.zeros(n-r, dtype=np.int16)
        for i in range(r+1):
            if i & r == i:
                expected ^= g[i:n-r+i] & 1
        check(np.all((row & 1) == expected))
        ends = time[(w == 0) & (schedule == r)]
        a = ends-last[ends]
        prev = np.maximum(last[r:], r-1)
        longest = np.maximum.accumulate(time[r:]-prev)
        record = longest[ends-r-1] < a
        markers = np.maximum.accumulate(np.where(row % 3 != 0, time[:-r], -1))
        hit = markers[ends-r] == a-1
        counts = [len(ends), int(record.sum()), int(hit.sum()), int((record & hit).sum())]
        totals += counts
        print(r, *counts)
        if np.any(record & hit):
            print("endpoints", ends[record & hit][:50])
    print("totals", totals)
    check(int(upper[-1]) == 10 and np.all(totals == [524570, 15, 0, 0]))


if __name__ == "__main__":
    main()
