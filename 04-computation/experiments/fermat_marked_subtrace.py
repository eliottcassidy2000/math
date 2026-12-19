"""Projected certificates for the marked F5 invariant degree."""
from math import lcm
from collections import Counter


def check(condition):
    if not condition:
        raise AssertionError


def factors(n):
    p = 2
    while p*p <= n:
        if n%p == 0:
            yield p
            while n%p == 0:
                n //= p
        p += 1
    if n > 1:
        yield n


def order(a, d, t):
    return (pow(a,t,d) == 1 and
            all(pow(a,t//r,d) != 1 for r in factors(t)))


def check_cosets():
    p,ell = 641,6700417
    P = p*ell
    check(P == 2**32+1)
    check(list(factors(p)) == [p] and list(factors(ell)) == [ell])
    check(order(5,ell,ell-1))
    size = (ell-1)//6
    roots = [pow(5,i*size,ell) for i in range(6)]
    tag = lambda a: roots.index(pow(a,size,ell))
    check([tag(a) for a in (2,3,p,1+2**16)] == [0,0,0,3])
    check(order(3,p,640) and order(3,ell,558368))
    check(lcm(64,558368) == size)
    period = lcm(640,558368)
    check(order(3,P,period) and period == 11167360)
    check(pow(3,period//2,P) != P-1)
    check(period*64 == (p-1)*size)
    b = Counter(tag(1+2**j) for j in range(2,31))
    hits = [b[i]+b[(i+3)%6] for i in range(6)]
    check(hits == [13,8,8,13,8,8])
    print('b counts, paired counts', [b[i] for i in range(6)],hits)
    return p,ell


def certificate(p,ell):
    width = 1<<16
    check(p*ell % width == 1)
    # vectors[x] is a 13-bit mask of the parity in each cycle at x=r-1
    # after forgetting the high 16 bits.
    vectors = [0]*width
    step = pow(5,6,ell)
    for i in range(6):
        residues = bytearray(width)
        r = pow(5,i,ell)
        for _ in range((ell-1)//6):
            residues[r%width] ^= 1
            r = r*step % ell
        rolling = 0
        for t in range(width+p-1):
            rolling ^= residues[(ell*t)%width]
            if t >= p:
                rolling ^= residues[(ell*(t-p))%width]
            if t >= p-1:
                x = (ell*t-1)%width
                rare = residues[(ell*(x+1))%width]
                vectors[x] ^= ((rolling ^ rare) << i) | (rare << (i+6))
    for a in range(1,p):
        vectors[(ell*a-1)%width] ^= 1<<12

    def row(holes):
        mask = sum(1<<i for i in holes)
        answer = 0
        for x, v in enumerate(vectors):
            if x & mask == 0:
                answer ^= v
        return answer

    top = row([0,1])
    values = [row([0,1,j]) for j in (2,5,8,11,13)]
    check(top == 0xfc0 and values == [0x780,0xa00,0xe76,0x506,0x6f9])
    mark = 0
    for v in values:
        mark ^= v
    check(mark == 9 and row([0,1,7]) == 0x27f)
    counts = Counter((mask&top).bit_count() % 2 for mask in range(1<<13)
                     if (mask&mark).bit_count() % 2)
    check(counts[0] == counts[1] == 2048)
    # The adjacent two-bit tests determine all three-hole rows.
    from functools import reduce
    from operator import xor
    total = lambda rows: reduce(xor, rows, 0)
    corr = [top]
    for j in range(2,16):
        corr.append(row([0,1,j]) ^ (top if j%2 else 0) ^ total(corr[1:]))
    corr.append(total(corr[1::2]))
    corr.append(0)
    corr.extend(corr[-2:0:-1])
    check(len(corr) == 32)
    rows = {0,top}
    for i in range(1,31):
        for j in range(i+1,32):
            bit = (top if (i+j)%2 else 0) ^ total(
                corr[u-v] for u in range(i) for v in range(j))
            if j < 16:
                check(row([0,i,j]) == bit)
            rows.add(bit)
    check(mark not in rows)
    check([row([0,1,j]) for j in (10,15)] == [3,10])
    check(3 ^ 10 == mark)
    print("minimal certificate among degrees >= 29: two rows", len(rows), "distinct rows")
    tests = [top] + [row([0,1,j]) for j in (2,3,5,7,8,9,10,11,13,14)]
    check(tests == [0xfc0,0x780,0x6c0,0xa00,0x27f,0xe76,0x898,0x3,0x506,0x6f9,0x1c70])
    null = [x for x in range(1<<13) if all((x&t).bit_count()%2 == 0 for t in tests)]
    check(null == [0,0x3f,0x1fc0,0x1fff])
    print('degree 30 row, five degree 29 rows, XOR',
          hex(top),list(map(hex,values)),hex(mark))


def units():
    p, q = 641, 6700417
    n = 22
    B = 1<<n
    a = bytearray(B//8)
    for u, v in ((p,q),(q,p)):
        for r in range(1,1+((v-1)%B)):
            x = (r*u-1) % B
            a[x>>3] ^= 1 << (x&7)
    y = int.from_bytes(a,'little')
    low = [int.from_bytes(bytes([b])*(B//8),'little') for b in (85,51,15)]
    for i in range(3,n):
        low.append(int.from_bytes((bytes([255])*(1<<(i-3))+bytes(1<<(i-3)))*(B>>(i+1)),'little'))
    for i in range(1,n-1):
        for j in range(i+1,n):
            check((y&low[0]&low[i]&low[j]).bit_count()%2 == 0)
    check((y&low[0]&low[1]&low[7]&low[14]).bit_count()%2 == 1)
    print('nonunit indicator, low-window triples vanish, witness holes', (0,1,7,14))


def small_transform(n):
    k = 1 << n
    m = k//2
    Q = 1 << m
    P = Q*Q+1
    from fermat_trace_pair import Field
    f = Field(k)
    # t[r] = zeta^r + zeta^(-r)
    u = f.inv(next(i for i in range(1,P-1) if f.trace(i,k)))
    t = [0,u]
    for _ in range(P-1):
        t.append(f.mul(u,t[-1]) ^ t[-2])
    check(t[P] == 0 and all(t[1:P]))
    def chi(v):
        t1,t2 = 0,0
        for _ in range(m):
            t2 ^= f.mul(t1,v)
            t1 ^= v
            v = f.square(v)
        check(t1 < 2 and t2 < 2)
        return t1 ^ t2
    seeds = [1]+[1+(1<<j) for j in range(2,k-2)]  # 3 toggles off
    shifts = [a*(1<<j)%P for a in seeds for j in range(k)]
    check(len({min(a,P-a) for a in shifts}) == k*(k-3))
    for index in range(1,(P+1)//2):
        lifted = t[index]
        other = f.sigma(lifted,m)
        val = chi(lifted ^ other) ^ chi(f.mul(lifted,other))
        true = 0
        for a in shifts:
            true ^= t[index*a%P] ^ t[index*a*(1+Q)%P]
        check(val == true)
    print('transform checked on opposite pairs', n,(P-1)//2)


if __name__ == '__main__':
    certificate(*check_cosets())
    units()
    for n in (3,4):
        small_transform(n)
