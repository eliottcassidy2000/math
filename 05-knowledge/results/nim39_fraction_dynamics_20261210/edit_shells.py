"""Check complete small finite Collatz edit components and their loops."""
code = [0]
for h in range(1,10):
    half = len(code)
    new = []
    for x in range(half):
        new.extend((2*code[x], 1+2*code[(3*x+2) % half]))
    code = new
    n = len(code)
    parent = list(range(n))
    loops = set()

    def root(d):
        while parent[d] != d:
            parent[d] = parent[parent[d]]
            d = parent[d]
        return d

    for x in range(n):
        for y in range(x+1):
            d, s = x ^ y, code[x] ^ code[y]
            parent[root(d)] = root(s)
            if d == s:
                loops.add(d)
    expected = [{0}]
    if h == 1:
        expected.append({1})
    else:
        expected.extend(set(range(a,n,4)) for a in (1,3))
        expected.extend(set(range(1 << k,n,2 << k)) for k in range(1,h))
    assert all(len({root(d) for d in group}) == 1 and group & loops for group in expected)
    assert len({root(d) for d in range(n)}) == len(expected)
    print(h,len(expected))
