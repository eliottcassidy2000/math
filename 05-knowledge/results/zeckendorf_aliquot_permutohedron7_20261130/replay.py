from itertools import product
from collections import Counter
from math import lcm

def board(gaps):
    anchors = [0]
    for t in gaps:
        anchors.append(anchors[-1] + t + 1)
    n = 1 + anchors[-1]
    rows = [((1 << n) - (1 << (v+1))) for v in range(n)]
    for a,b in zip(anchors, anchors[1:]):
        rows[a] ^= 1 << b
        rows[b] ^= 1 << a
    return rows, anchors

def hp(rows):
    n = len(rows)
    dp = [Counter() for _ in range(1 << n)]
    for v in range(n):
        dp[1<<v][v] = 1
    for s in range(1, 1<<n):
        for v,c in dp[s].items():
            nxt = rows[v] & ~s
            while nxt:
                b = nxt & -nxt
                nxt ^= b
                dp[s|b][b.bit_length()-1] += c
    return sum(dp[-1].values())

def odd_cycles(rows):
    out = Counter()
    for lo in range(len(rows)):
        def dfs(last, mask):
            if mask.bit_count() % 2 and mask.bit_count() >= 3 and rows[last] & (1<<lo):
                out[mask] += 1
            nxt = rows[last] & ~mask & ~((1 << (lo+1))-1)
            while nxt:
                b = nxt & -nxt
                nxt ^= b
                dfs(b.bit_length()-1, mask|b)
        dfs(lo,1<<lo)
    return out

def intervals(gaps, x):
    m = len(gaps)
    dp = [1] + [0]*(m+1)
    for j in range(1,m+2):
        dp[j] = dp[j-1]
        t = 0
        for i in range(j-2,-1,-1):
            t += gaps[i]
            d = j-1-i
            colors = (1 << (t-1)) if t else int(d % 2 == 0)
            dp[j] += x*colors*dp[i]
    return dp[-1]

def fib(k):
    a,b = 0,1
    for _ in range(k):
        a,b=b,a+b
    return a

def runs(active):
    a = 0
    while a < len(active):
        if not active[a]:
            a += 1
            continue
        b = a+1
        while b < len(active) and active[b]: b += 1
        yield a,b
        a = b

def pack_to_word(active, odd):
    m = len(active)
    word = [0]*(2*m-1)
    word[::2] = [1-bit for bit in active]
    for a,b in runs(active):
        assert sum(odd[a:b]) % 2 == (b-a)%2
        for j in range(a,b-1):
            word[2*j+1] = odd[j]
    return tuple(word)

def word_to_pack(word):
    active = tuple(1-bit for bit in word[::2])
    odd = [0]*len(active)
    for a,b in runs(active):
        for j in range(a,b-1):
            odd[j] = word[2*j+1]
        odd[b-1] = ((b-a)-sum(odd[a:b-1]))%2
    return active,tuple(odd)

def main():
    checked = 0
    for m in range(1,6):
        for gaps in product(range(4),repeat=m):
            if sum(gaps)+m+1 > 11: continue
            rows,A = board(gaps)
            assert hp(rows) == intervals(gaps,2)
            hist = Counter()
            for mask,v in odd_cycles(rows).items():
                i,j = A.index((mask&-mask).bit_length()-1), A.index(mask.bit_length()-1)
                hist[i,j] += v
            for i in range(m):
                for j in range(i+1,m+1):
                    t,d = sum(gaps[i:j]),j-i
                    assert hist[i,j] == ((1<<(t-1)) if t else int(d%2==0))
            if all(gaps):
                assert hp(rows) == __import__('math').prod(1+2**t for t in gaps)
            checked += 1
    for m in range(1,10):
        codes = set()
        for w in product((0,1),repeat=2*m-1):
            if any(a and b for a,b in zip(w,w[1:])): continue
            p = word_to_pack(w)
            assert pack_to_word(*p) == w
            codes.add(p)
        assert len(codes) == fib(2*m+1) == intervals([1]*m,1)
        assert 3**m == intervals([1]*m,2)
    for a,b in product(range(1,4),repeat=2):
        assert intervals([a,0,b],2) == 2*(1+2**a)*(1+2**b)-1
    print('Exact cycles and subset-DP paths on',checked,'gap boards; Zeckendorf round trips m=1..9.')
    for k in range(1,5):
        q = 7**k
        M = 6*7**(k-1)
        u = {pow(3,m,q) for m in range(M)}
        r = {pow(-2,m,q) for m in range(M)}
        s = {pow(2,m,q) for m in range(M)}
        assert len(u) == len(r) == M and len(s) == M//2
        assert all((pow(3,m,q)*pow(-2,m,q)-pow(-6,m,q))%q == 0 for m in range(M))
        a,b=1,2
        start=a,b
        P=0
        while True:
            a,b=b,(3*b-a)%q
            P+=1
            if (a,b)==start: break
        assert P == 8*7**(k-1) and lcm(M,P)==24*7**(k-1)
    print('3, -2, 2 and odd Fibonacci periods mod 7^k, k=1..4.')
    print('m=4: marked weight 21; all unweighted packs 34; full path count 81; aliquot 40.')

if __name__ == '__main__':
    main()
