"""Fourth differences, signed matchings, and cubic endpoint probes."""
from itertools import product
from chan_pak_two_apex_23_61 import transfer
from chan_pak_splice_direct_dp import board, paths


def mixed(f, w, sites, masks):
    total = 0
    for s in product(range(2),repeat=len(sites)):
        v = list(w)
        for j,b,d in zip(sites,masks,s):
            v[j] = (v[j] & (3-b)) | (b*d)
        total += (-1)**(len(s)-sum(s))*f(v)
    return total


def formulas(A,B,C):
    a,b,c = 2**(A-1),3**(B-1),2**(C-1)
    x,z = int(A == 1),int(C == 1)
    vals = (a+x)*(c+z), 2*a*b*c+x*c+a*z, 2*a*c*(1+b)
    d,r,t = vals
    assert d-r+t == 3*a*c+x*z
    assert (max(vals) == 4) == (A == B == C == 1)
    return vals


def counts(w):
    return transfer(tuple(w))[0]


def frame(w,p,q):
    # Left and right blocks are empty, a point, or a directed triangle.
    rows = board(p+w+q, ())
    n = len(p)+len(w)+len(q)
    for a,part in ((0,p),(n-len(q),q)):
        if len(part) == 3:
            rows[a] ^= 1 << (a+2)
            rows[a+2] ^= 1 << a
    return paths(rows)


def load(v):
    if len(v) == 3:
        # Three singleton starts with complementary directed edge,
        # three starts of a two-path, and three starts of a full path.
        return sum(k&1 for k in v)
    return sum((k&1) << j for j,k in enumerate(v[::-1]))


def cube(p,q,t,direct=False):
    f = (lambda v: frame(v,p,q)) if direct else (lambda v: counts(p+v+q))
    h = (3 if direct and len(p)==3 else 1)*(3 if direct and len(q)==3 else 1)
    def read(v):
        return load(v) if direct else sum((b&1) << j for j,b in enumerate(v[::-1]))
    left = read(p)+t
    right = read([3-b for b in q[::-1]])+1-t
    vals = []
    for mask,z in zip([(2,2,1),(1,2,2)],(32*left-4*right,4*left-32*right)):
        v = mixed(f,[t]*7,[1,3,5],mask)
        assert v == h*z, (p,q,mask,t,v,h*z)
        vals.append(v)
    return vals


def main():
    for A,B,C in product(range(1,5),repeat=3):
        sites = [0,A,A+B,A+B+C]
        for mask,z in zip([(2,2,1,1),(2,1,2,1),(2,1,1,2)],formulas(A,B,C)):
            assert mixed(counts,[0]*(sites[-1]+1),sites,mask) == z
    for p,q in (([],[]),([1],[]),([],[2]),([1,2,3],[2,0,1])):
        print(p,q,[cube(p,q,t) for t in (0,1)])
    for p,q in (([1,0,3],[]),([],[3,0,2])):
        for t in (0,1):
            cube(p,q,t,True)
    print("All 64 gap triples. Both directed triangle placements.")


if __name__ == "__main__":
    main()
