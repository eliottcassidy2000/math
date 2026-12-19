"""Finite checks for the packing and invariant obstructions of the tripling carry rule."""


def check(test):
    if not test:
        raise AssertionError()


def geometry(r):
    b = 1
    while b < 1 << r:
        b *= 3
    c = b.bit_length()
    ell = c-1
    center = 2*r+ell+c
    width = 4*r+4*ell+1
    check(width + c + 2*(r-1) <= 11*r+5)
    return b, c, ell, center, width


def carry_checks():
    count = 0
    for r in range(1,129):
        b, c, ell, z, width = geometry(r)
        for h in range(z-r+1,z+r):
            j = h-2
            s = 1 << (j-ell)
            masks = []
            for x in (1,3):
                t = x << j
                u,v = b*s,b*t
                check(j - s.bit_length() + 1 >= r)
                check((u | v | (u+v)) >> (width-c-r+1) == 0)
                check((u | v | (u+v)) % (1 << (c+r-1)) == 0)
                masks.append(u ^ v ^ (u+v))
            check(masks[0] ^ masks[1] == 1 << h)
            count += 1
    print("paired carries",count)


def reduce_row(row,basis):
    while row and row.bit_length() in basis:
        row ^= basis[row.bit_length()]
    return row


def insert(row,basis):
    row = reduce_row(row,basis)
    if row:
        basis[row.bit_length()] = row


def local_check(r):
    # Basis of all nonconstant monomials of ordinary diameter < r.
    b, _, _, z, width = geometry(r)
    monos = [m << i for i in range(width)
             for m in range(1, 1 << min(r,width-i),2)]

    def evaluations(word):
        return sum(1 << i for i,m in enumerate(monos) if word & m == m)

    one, two = {},{}
    target = [evaluations(x << (z-r+1)) for x in range(1, 1 << (2*r-1))]
    for n,y in enumerate(range(b, 1 << width,b),1):
        row = evaluations(y)
        insert(row,one)
        insert(row | (evaluations(y//b) << len(monos)),two)
        if n%256 == 0 or n <= 100 or y+b >= 1 << width:
            if all(reduce_row(t,one) == reduce_row(t,two) == 0 for t in target):
                print("radius, monomials, multiples, ranks, nonempty packets",
                      r,len(monos),n,len(one),len(two),len(target))
                return
    raise AssertionError()


def tensor_checks(r):
    b,c,ell,_,_ = geometry(r)
    z = 2*r + ell + c
    width = z + 2*r + 3*ell + 1
    monos = [m << i for i in range(width)
             for m in range(1, 1 << min(r,width-i),2)]

    def e(word):
        return sum(1 << i for i,m in enumerate(monos) if word & m == m)

    # Find a linear combination of allowed-input evaluations with P(V)=0
    # including the constant, and P(W)=D_u(W). Then Q=D_u+P kills W.
    target = [e((x << (z-r+1))*b) for x in range(1,1 << (2*r-1))]
    check((max(1,2**(2*r-1)-1) << (z-r+1))*b < 1 << width)
    basis = {}
    for x in range((1 << width)//b):
        insert((1 << (2*len(monos))) | (e(x) << len(monos)) | e(x*b),basis)
        if (x < 150 or x%256 == 0) and all(not reduce_row(t,basis) for t in target):
            print("tensor radius, sites, monomials, evaluations, rank, functionals",
                  r,width,len(monos),x+1,len(basis),len(target))
            return
    raise AssertionError()


def quotient_stratum(k,d,expected):
    # One additive-order stratum, enumerated in units modulo d.
    from math import gcd
    p = (1 << k)+1
    check(p%d == 0)
    seen, total, count = bytearray(d), 0, 0
    for s in range(1,d):
        if seen[s] or gcd(s,d) != 1:
            continue
        a = s
        r = s*(p//d)
        total ^= ((r-1) ^ (3*r % p-1)).bit_count() % 2
        count += 1
        for _ in range(2*k):
            check(not seen[a])
            seen[a] = 1
            a = a*2 % d
        check(a == s)
    check(total == expected)
    print("width, additive order, classes, XOR",k,d,count,total)


if __name__ == "__main__":
    carry_checks()
    for radius in [1,2]:
        local_check(radius)
        tensor_checks(radius)
    for width in [4,8,16]:
        quotient_stratum(width,(1 << width)+1,1)
    for d in [641,6700417]:
        quotient_stratum(32,d,int(d%12 == 5))

