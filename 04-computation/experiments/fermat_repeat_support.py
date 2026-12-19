"""All multipliers on both repeat destinations at F3 and F4."""
from fermat_trace_pair import Field,check


def run(n):
    k = 1<<n
    m,Q = k//2, 1<<(k//2)
    P = Q*Q+1
    f = Field(k)
    a = f.inv(next(x for x in range(1,P-1) if f.trace(x,k)))
    t = [0,a]
    for _ in range(P-1):
        t.append(f.mul(a,t[-1])^t[-2])
    check(t[P] == 0 and all(t[1:P]))
    B = {i for i in range(1,P) if t[i] ^ f.sigma(t[i],m) == 1}
    A = {(1+Q)*i % P for i in B}
    reps = [i for i in B if i == min(i, P-i, i*Q%P, -i*Q%P)]
    check(len(reps)*4 == len(B))
    H = {pow(2,j,P) for j in range(2*k)}
    standard = [H,{r*(1+Q)%P for r in H}]
    full, peak = [0,0], [0,0]
    for mult in range(1,P):
        # Signed nonadjacent expansion from (3r-1)-(r-1) = 2r mod P.
        r = mult*(P//2+1)%P
        a,b = 3*r%P-1, r-1
        S = [((a>>i)&1)-((b>>i)&1) for i in range(k)]
        check(all(not (S[i] and S[i-1]) for i in range(k)))
        sites = sorted({i%m for i,c in enumerate(S) if c})
        d,start = max((y-x,y%m) for x,y in zip(sites,sites[1:]+[sites[0]+m]))
        v = [0,0]
        for i,c in enumerate(S):
            j = (i-start)%k
            v[j//m] += (-c if i<start else c) << (j%m)
        check(((v[0]+Q*v[1])*(1<<start)-mult)%P == 0)
        hits = [0,0]
        for i in reps:
            j = i*mult%P
            hits[0] += j in B
            hits[1] += j in A
        for s, count in enumerate(hits):
            if count == len(reps):
                full[s] += 1
            if mult in standard[s]:
                check(count == len(reps))
            else:
                M = 2*max(map(abs,v)) if s else sum(map(abs,v))
                check(count <= M and 3*M*(1<<d) < 8*Q)
                peak[s] = max(peak[s],count)
    print('n, multipliers, seeds, full B/A, largest nonstandard B/A',
          n,P-1,len(reps),full,peak)


if __name__ == '__main__':
    run(3)
    run(4)
