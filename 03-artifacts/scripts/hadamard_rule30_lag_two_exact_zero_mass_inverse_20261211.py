"""Exact replay of the lag-two inverse norm and zero-mass norm."""
from itertools import product

checks = pair_checks = 0
for a,b in [(1,1), (1,2), (2,3), (1,4), (3,7), (5,6)]:
    Q = a+b
    w = (a,b)
    # All inverse entries have this common denominator per position.
    D = a*b
    r = Q*D//min(w)
    c = Q*D//max(w)
    for terminal in (0,1):
        for d in range(1,8):
            bits = list(product((0,1), repeat=d))
            def row(u):
                out=[]
                for v in bits:
                    t = 1
                    for i in range(d):
                        nxt = v[i+1] if i+1<d else terminal
                        if v[i]==0:
                            t *= Q*D//w[nxt] if u[i]==nxt else 0
                        else:
                            t *= D if u[i]!=nxt else -w[1-nxt]*D//w[nxt]
                    out.append(t)
                return out
            rows = [row(u) for u in bits]
            den = D**d
            B = (Q*D//w[terminal])*r**(d-1)
            assert all(sum(R)==den for R in rows)
            assert max(sum(map(abs,R)) for R in rows)==2*B-den
            target = B if d==1 else B+(c*((Q*D//w[terminal])*r**(d-2)-D**(d-1)))
            distances = [sum(abs(x-y) for x,y in zip(R,S)) for i,R in enumerate(rows) for S in rows[:i]]
            assert max(distances)==2*target
            rare = w.index(min(w))
            first = (rare,)*(d-1)+(terminal,)
            second = (1-first[0],)+first[1:]
            R,S = rows[bits.index(first)], rows[bits.index(second)]
            assert sum(abs(x-y) for x,y in zip(R,S))==2*target
            checks += 1
            pair_checks += len(distances)
print(checks, "charts;", pair_checks, "row pairs; all exact")
