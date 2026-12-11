"""Two genuine tournament ports with a stationary physical +2 arc."""
from collections import Counter
from itertools import permutations, product

LO=( (3,5,6), (0,4,5,6), (0,1,3,6), (1,4), (0,2,5,6), (2,3,6), (3,) )
HI=( (1,3,5,6), (4,5,6), (0,1,3,6), (1,4), (0,2,5,6), (2,3,6), (3,) )

def certificate(board):
    out=Counter()
    for order in permutations(range(5)):
        for slots in product(((),(5,),(6,),(5,6)),repeat=6):
            w=tuple(v for chunk in zip(slots,((z,) for z in (*order,-1))) for block in chunk for v in block)[:-1]
            if not (5 in w and 6 in w):
                continue
            if all(b in board[a] for a,b in zip(w,w[1:])):
                out[w.count(5),w.count(6)]+=1
    return out

X=certificate(LO)
Y=certificate(HI)
assert X=={(1,1):89,(1,2):44,(2,1):89,(2,2):44,(3,1):24,(3,2):12}
assert Y-X=={(1,1):2} and X-Y=={}

def dp(board,k,l):
    profile=[0,1,2,3,4]+[5]*k+[6]*l
    n=len(profile)
    adj=[0]*n
    for i,a in enumerate(profile):
        for j,b in enumerate(profile):
            if (a==b and i<j) or (a!=b and b in board[a]):
                adj[i]|=1<<j
    D=[[0]*n for _ in range(1<<n)]
    full=(1<<n)-1
    for i in range(n):
        D[1<<i][i]=1
    for s,row in enumerate(D):
        for i,value in enumerate(row):
            if value:
                rem=adj[i]&(full^s)
                while rem:
                    low=rem&-rem
                    rem^=low
                    D[s|low][low.bit_length()-1]+=value
    return sum(D[-1])

for k,l in product(range(1,5),repeat=2):
    cl=(1<<l)*(12*3**k+8*(1<<k)-8)+(1<<k)-1
    assert dp(LO,k,l)==cl and dp(HI,k,l)==cl+2
print("Both exact route tables and all 32 subset-DP checks passed.")
