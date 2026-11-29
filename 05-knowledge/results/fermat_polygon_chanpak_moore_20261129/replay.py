from math import factorial

FACTORS = {
    5: 641, 6: 274177, 7: 59649589127497217, 8: 1238926361552897,
    9: 2424833, 10: 45592577, 11: 319489, 12: 114689,
    13: 2710954639361, 14: 1784180997819127957596374417642156545110881094717*2**16+1,
    15: 1214251009, 16: 825753601,
}

def odd_prime_divisors(n):
    return {p for p in range(3,n+1,2)
            if n%p==0 and all(p%t for t in range(2,int(p**0.5)+1))}

def paths(n, mask):
    arcs = [0]*n
    k = 0
    for i in range(n):
        for j in range(i+1,n):
            a,b = (j,i) if mask>>k&1 else (i,j)
            arcs[a] |= 1<<b
            k += 1
    dp = [[0]*n for _ in range(1<<n)]
    for i in range(n):
        dp[1<<i][i] = 1
    for s in range(1,1<<n):
        for i,val in enumerate(dp[s]):
            if val:
                choices = arcs[i]&~s
                while choices:
                    bit = choices&-choices
                    dp[s|bit][bit.bit_length()-1] += val
                    choices ^= bit
    return sum(dp[-1])

def main():
    for m,q in FACTORS.items():
        assert q>1 and q.bit_length() < (1<<m) and pow(2,1<<m,q)==q-1
    assert factorial(6500).bit_length() < (1<<17)
    for n in range(3,10):
        assert paths(n,1<<(n-2)) == (1<<(n-2))+1
    for goal,(n,mask) in {
        35:(7,1605065), 49:(7,1393169), 63:(8,142401823),
        77:(7,1531829), 119:(8,261144388), 343:(8,240133565),
    }.items():
        assert paths(n,mask)==goal
    moore_degrees = [2,3,7,57]
    possible_odd = {}
    for d in moore_degrees:
        args = [d*d+1,d,d-1]+[d-k for k in moore_degrees if k<d]
        possible_odd[d]=set.union(*(odd_prime_divisors(x) for x in args))
    assert possible_odd[57] == {3,5,7,11,13,19}
    print("F5 through F16 certified composite; 6500! bits:", factorial(6500).bit_length())
    print("Coarse odd prime-order Moore automorphism filters:", possible_odd)

if __name__ == '__main__':
    main()
