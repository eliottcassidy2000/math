"""Independent rotation control for the degree maximum and the q=0 pivot."""
from itertools import product
from math import comb, factorial

from two import state, code, decode, flags, check


def run(n):
    peaks = [-1]*(n-1)
    starts = set()
    for counts in product(*(range(h) for h in range(2,n))):
        H = tuple(h for h, s in enumerate(counts, 2) for _ in range(s))
        w = state(n,H)
        d = sum(w.index(i) > w.index(i+1) for i in range(1,n))
        # Direct clockwise definition of eta in Defant (2).
        eta = 0
        for i in range(1,n-1):
            start = (w.index(i+1)+1) % n
            while w[start] != i:
                if w[start] > i+1:
                    eta += i
                start = (start+1) % n
        E = comb(n,3) - eta
        check(E == sum(n-h for h in H))
        peaks[d] = max(peaks[d], E)
        lam, p = flags(H)
        N = n + (lam[-1] if H else 0)
        R = decode([x-j for j,x in enumerate(p,1)],N)
        C = decode([n-j+x for j,x in enumerate(lam,1)],N)
        sig = tuple(R[C.index(i)] for i in range(1,N+1))
        check(sum(code(sig)) == E)
        starts.add(tuple((j,x) for j,x in enumerate(sig,1) if x != j))
    check(len(starts) == factorial(n-1))
    costs = sorted((h*(n-h) for h in range(2,n)), reverse=True)
    check(peaks == [sum(costs[:d])-comb(d+1,2) for d in range(n-1)])
    print("n", n, "distinct pivots",len(starts),"maximum degrees",peaks)


if __name__ == "__main__":
    for n in range(3,10):
        run(n)
