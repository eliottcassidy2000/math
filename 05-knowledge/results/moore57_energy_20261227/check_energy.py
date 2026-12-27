"""Integer parameter elimination for the first nonzero column of Z in GAP.md."""
from collections import Counter
from math import isqrt


def possible(limit):
    rejected = Counter()
    witnesses = []
    for h in range(92, limit//2 + 1):
        W = h*(h-58)
        extra = limit - 2*h
        for s in range(2, 57):
            # ceil((4900/s-52)/71), at least 2
            g = max(2, (4900-52*s+71*s-1)//(71*s))
            for r in range(1, h+1):
                if r*(g-2)>extra or max(0,r-extra)*(71-s)*(70-s)>W:
                    continue
                cap = 52*r if r>1 else (h-s)//2
                for V in range(0, cap+1):
                    if V*(V-r)>W*r:
                        break
                    n = max(0, 57*r-V-r*r//2)
                    q = (n+r-1)//r
                    if q*(s-1)>h-1:
                        rejected["partners"] += 1
                        continue
                    m = max(q, n-r*(r-1)//2)
                    if V*(V-r)+r*m*s*(s-2)>W*r:
                        rejected["incidence"] += 1
                        continue
                    # Count a support column and its forced partners together.
                    cap_u = min(35, isqrt(52+71*(2+extra//2)))
                    for u in range(1, cap_u+1):
                        if s*u<70:
                            continue
                        left = (70-u)**2*(q*q*(s-1)+h-1)
                        right = (h-1)*(s-1)*(142*s+71*extra+h-s-u*u)
                        if left <= right:
                            witnesses.append((h,s,r,V,q,u))
                            break
                    else:
                        rejected["squared norm"] += 1
    return rejected, witnesses


if __name__ == "__main__":
    counts, ok = possible(224)
    print("224, rejected after first bounds", sorted(counts.items()))
    print("surviving parameter tuples", len(ok))
    assert not ok
    candidates = possible(226)[1]
    print("226, first unexcluded numerical tuple h,s,r,V,q,u", candidates[0])
    assert 95*19*17 > 4*120*62 and 10*52*51 > 120*62
    assert [lam for lam in range(-130,131)
            if lam%15 == 7 and (lam*lam+lam-56)%71 == 0] == [-8,7]
    print("score of a completion", 52*2968)
    print("nonbinary score at least", 52*2968+71*226)
