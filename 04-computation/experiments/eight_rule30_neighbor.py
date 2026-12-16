"""Integer certificate for the moving two-product observation of Rule 30."""


def check(ok):
    if not ok:
        raise ArithmeticError('certificate failure')


def sons(z):
    return {((2*z+l) ^ (z | (z >> 1) | 8*r)) & 15
            for l in (0, 1) for r in (0, 1)}


def label(x, y):
    return ((x >> 1) & (x >> 2) & 1) ^ ((y >> 2) & (y >> 3) & 1)


def graph():
    return {(x,y): {(s,t) for s in sons(x) for t in sons(y)
                    if s % 2 == t % 2 and label(x,s) == label(y,t)}
            for x in range(16) for y in range(16) if x % 2 == y % 2}


def test_graph():
    G=graph()
    check(len(G)==128 and sum(map(len,G.values()))==288)
    D={s for s in G if s[0]==s[1]}
    R=set(D)
    stack=list(R)
    for s in stack:
        for t in G[s]-R:
            R.add(t)
            stack.append(t)
    A={s for s in G if G[s]}
    U=A-R
    check((len(D),len(R),len(A),len(U))==(16,36,92,68))
    check(all((a^b)&2==0 for a,b in R&A))
    V=R
    for size in (36,24,18,16):
        check(len(V)==size)
        if size!=16:
            V={s for s in V if G[s]&V}
    check(V==D)
    prev={s:set() for s in U}
    for s in U:
        for t in G[s] & U:
            prev[t].add(s)
    weights={s:s[0]&1 for s in U}
    for _ in range(10):
        old=weights
        weights={s:(s[0]&1)+max([0]+[old[t] for t in prev[s]]) for s in U}
    check(weights==old)
    check([list(weights.values()).count(j) for j in range(4)]==[18,26,16,8])
    print("states, transitions, live, from diagonal, remainder, black budget",
          len(G),sum(map(len,G.values())),len(A),len(R),len(U),max(weights.values()))

    def valid(path):
        return all(a%2==b%2 for a,b in path) and all(
            c in sons(a) and d in sons(b) for (a,b),(c,d) in zip(path,path[1:]))

    hostile=[(0,0),(1,1),(2,2),(7,7),(0,8),(1,13),(2,4),(7,7),(0,0)]
    check(valid(hostile) and hostile[0]==hostile[-1])
    check(all(a%2==i%2 for i,(a,b) in enumerate(hostile)))
    check(any(t not in G[s] for s,t in zip(hostile,hostile[1:])))
    check((hostile[6][0]^hostile[6][1])&2)
    print("center-only loop",hostile)
    short=[(3,7),(13,1),(5,3)]
    check(valid(short) and all(t in G[s] for s,t in zip(short,short[1:])))
    check(all(a&1 for a,b in short) and short[-1] in A and (5^3)&2)
    print("three-black ambiguity",short)


def check_currents():
    # Physical signed sites. Compute the collision current as a sum of
    # individually transported source rows, independently of differencing.
    rows=[{0}]
    for t in range(260):
        x=rows[-1]
        rows.append({i for i in range(-t-1,t+2)
                     if (i-1 in x)!=(i in x or i+1 in x)})
    def linear(v):
        return v ^ {i-1 for i in v} ^ {i+1 for i in v}
    products=[{i for i in x if i+1 in x} for x in rows]
    f=[(1 in n) ^ (2 in m) for n,m in zip(products,products[1:])]
    for h in [4,8,16,32,64,128]:
        C=[]
        for t in range(h+2):
            v=set()
            for j in range(t,t+h):
                v=linear(v)^products[j]
            C.append(v)
        R=[y ^ linear(x) for x,y in zip(C,C[1:])]
        for t in range(h):
            check((0 in C[t])==((0 in rows[t])^(0 in rows[t+h])))
            check(((1 in R[t]) ^ (2 in R[t+1]) ^ (t in (h-3,h-1))) == (f[t]^f[t+h]))
    print('physical current checks passed')


if __name__=='__main__':
    test_graph()
    check_currents()
