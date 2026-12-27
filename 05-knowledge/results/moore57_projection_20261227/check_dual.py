"""Integer inequalities for the case of an excess route between good vertices."""

def possible(D):
    for b in range(2, min(53, D // 2) + 1):
        for n in range(b, D + 1):
            for h in range(1, b):
                if 58 - b + 2 * (b - h) > D:
                    continue
                for g in range(b - h):
                    p = 57 - h - g
                    if p + h > n:
                        continue
                    # Smallest integer m with m>=h and n+2(m-1)>=57+(h-1)g.
                    m = max(h, 1 + (58 + (h - 1) * g - n) // 2)
                    if m + n - h <= D and 2 * p + m <= D:
                        return b, n, h, g, p, m
    return None


for D in range(0, 76, 2):
    assert possible(D) is None
print("No feasible parameters for any even surplus from 0 through 74.")
assert possible(76) is not None
print("First surviving parameters at 76 (b,n,h,g,p,m):", possible(76))
