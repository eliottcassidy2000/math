"""Finite controls for GILBREATH-SURVIVING-ARC.md.

For widths 2^k <= 128, each anchored shared bit J, every relative
translation, and every choice of higher tests, check whole-arc retention
and contraction. Low tests below J do not affect either property.
"""


def check(k):
    size = 1 << k
    examined = retained = empty = 0
    for bit in range(k):
        J = 1 << bit
        R = 2 * J
        for phase in range(size):
            positions = [t for t in range(R) if t & J and (t - phase) & J]
            if positions and positions[-1] - positions[0] + 1 != len(positions):
                raise ArithmeticError("arc", k, J, phase)
            for m in range(0, size, R):
                for n in range(0, size, R):
                    examined += 1
                    if not positions:
                        empty += 1
                        continue
                    for base in range(0, size, R):
                        left = base + positions[0]
                        right = base + positions[-1]
                        if (left & m, (left - phase) & n) != (
                                right & m, (right - phase) & n):
                            raise ArithmeticError("interior cut", k, J, phase, m, n)
                    x = positions[0]
                    prev = 1
                    old_period = R
                    for j in range(bit + 1, k):
                        H = 1 << j
                        if not (m | n) & H:
                            continue
                        a = m % (2 * H)
                        b = n % (2 * H)
                        count = sum((t & a) == a and (t - phase) & b == b
                                    for t in range(x, 2 * H, R))
                        if old_period * count > H * prev:
                            raise ArithmeticError("increased relative density")
                        if (m & n) & H:
                            overlap = abs(H - (phase % (2 * H)))
                            if old_period * count > (overlap + 2 * old_period) * prev:
                                raise ArithmeticError("shared bit contraction")
                        elif old_period * count != H * prev:
                            raise ArithmeticError("incorrect marginal density")
                        old_period, prev = 2 * H, count
                    retained += int(prev > 0)
    print(f"k={k} cases={examined} empty arcs={empty} retained={retained}")


if __name__ == "__main__":
    for k in range(1, 8):
        check(k)
