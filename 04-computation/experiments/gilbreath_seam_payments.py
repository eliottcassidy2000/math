"""Exact seam and payment-block checks, without the analytic prime inputs."""

from itertools import product


def check(marker, drivers):
    start = marker
    paid = 0
    events, charged = [], []
    bounded = marker < 3
    for t, driver in enumerate(drivers):
        child = abs(marker - driver)
        payment = min(marker, driver)
        assert child % 3 and max(marker, driver) == child + payment
        paid += payment
        if driver % 2:
            events.append(t)
        if child % 2 == 0 and payment % 2:
            assert child >= 2
            charged.append(t)
        bounded &= driver <= 3 and child <= 2
        marker = child
    if marker != 1:
        return 0, 0
    baseline = (3 * len(events) + 1) // 2
    assert paid == (baseline + (start - (2 - start % 2)) // 2
                    + 3 * sum(x // 6 for x in drivers))
    assert (paid == baseline) == bounded
    assert charged == events[len(events) % 2::2]
    return 1, int(bounded)


def check_blocks():
    panels = 0
    for n in range(1, 11):
        for bits in product((0, 1), repeat=n):
            pulses = [i for i, bit in enumerate(bits) if bit]
            for offset in (0, 1):
                paid = pulses[offset::2]
                for width in range(1, 6):
                    for shift in range(width):
                        occupied = {(x + shift) // width for x in pulses}
                        hits = {(x + shift) // width for x in paid}
                        assert len(hits) >= len(occupied) // 2
                        chosen = [min(x for x in paid if (x + shift) // width == j)
                                  for j in sorted(hits)[::2]]
                        assert all(y - x > width for x, y in zip(chosen, chosen[1:]))
                        panels += 1
    return panels


if __name__ == "__main__":
    total = accepted = tight = 0
    for n in range(8):
        for word in product((0, 3, 6, 9), repeat=n):
            for initial in (1, 2, 4, 5, 7, 8, 10, 11):
                valid, minimal = check(initial, word)
                total += 1
                accepted += valid
                tight += minimal
    assert check(1, (3, 3)) == (1, 1)
    assert check(7, (3, 3)) == (1, 0)
    assert check(1, (6, 6)) == (1, 0)
    # Without the marker condition two odd parents really can cancel.
    assert abs(3 - 3) == 0 and min(3, 3) % 2 == 1
    print("words", total, "terminal ones", accepted, "tight", tight,
          "panels", check_blocks())
