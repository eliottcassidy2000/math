"""Exact integer bounds for PARALLEL.md. Python 3, no dependencies."""
from itertools import combinations_with_replacement


def pairs(n):
    return 3*n*n//8


def eligible(r, sizes):
    cap = 0
    for i, a in enumerate(sizes):
        if r-a < 53:
            continue
        possible = sum(b for j, b in enumerate(sizes)
                       if j != i and a+b <= 3*r-212)
        if possible >= 106-r+a:
            cap += a
    return cap


def opposite_bound(u):
    m = u-83
    a, b = divmod(u, m)
    return (a*m*m+b*b)//4


def transition(previous, t):
    u = 224-t
    options = []
    for s in range(1, len(previous)-t):
        next_bound = previous[t+s]
        if next_bound < 0:
            continue
        a = s*s//4
        cap = min(next_bound + a,
                  next_bound + 4*a + pairs(s) - s*max(t-51, 0))
        if cap >= 0:
            options.append((s, a, next_bound, cap))
    if not options:
        return -1
    bound = min(pairs(t), opposite_bound(u),
                max(min(cap, u*a//s) for s,a,b,cap in options))
    for cost in range(60):
        upper = -1
        for s, a, b, cap in options:
            d = u + s*(cost-4)
            num = u*(b+pairs(s)+cost*a) - s*(159*t-2*pairs(t))
            if d > 0:
                val = min(cap, num//d)
            elif d*cap <= num:
                val = cap
            else:
                continue
            upper = max(upper, val)
        bound = min(bound, upper)
    return bound if bound >= max(0,53*u-pairs(u)) else -1


def main():
    caps = {r: 0 for r in range(54, 84)}
    cases = 0
    for sizes in combinations_with_replacement(range(57),4):
        r = sum(sizes)
        if r in caps:
            caps[r] = max(caps[r], eligible(r, sizes))
            cases += 1
    assert all(caps[r] < 108-r for r in range(54, 83))
    assert caps[83] >= 108-83
    print("Sorted tail profiles checked", cases)
    print("Maximum qualifying capacity", sorted(caps.items()))
    assert all(53*u-pairs(u)>opposite_bound(u) for u in range(85,119))
    print("Support gaps at 118 and 119",
          [53*u-pairs(u)-opposite_bound(u) for u in (118,119)])

    bounds = [[min(pairs(t), opposite_bound(224-t)) for t in range(106)]]
    while len(bounds) < 28:
        prev = bounds[-1]
        row = [transition(prev,t) for t in range(len(prev)-1)]
        while row and row[-1] < 0:
            row.pop()
        bounds.append(row)
    print("Upper bounds on zero slots by dimension",
          [len(row)-1 for row in bounds])
    for k in range(24,29):
        print(k, bounds[k-1])
    assert [len(row)-1 for row in bounds[23:28]] == [9,8,6,4,2]
    assert [bounds[k-1][-1] for k in (24,25,26)] == [7,0,1]


if __name__ == "__main__":
    main()
