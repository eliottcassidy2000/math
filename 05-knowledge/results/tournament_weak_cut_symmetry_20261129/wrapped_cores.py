"""Two weak-cut diameter-two tournaments with equal scores but different symmetry."""
from itertools import permutations

def build(steps):
    a=(1<<8)-2
    rows=[a]+[sum(1<<(1+(i+s)%7) for s in steps)|1<<8 for i in range(7)]+[1]
    return rows

def aut(steps):
    return sum(all(((j-i)%7 in steps)==((p[j]-p[i])%7 in steps)
                   for i in range(7) for j in range(i+1,7)) for p in permutations(range(7)))

def heights(rows):
    n=len(rows);dp=[[0]*n for _ in range(1<<n)]
    for i in range(n):dp[1<<i][i]=1
    for s,row in enumerate(dp):
        for i,h in enumerate(row):
            if h:
                q=rows[i]&~s
                while q:
                    x=q&-q;q^=x;dp[s|x][x.bit_length()-1]+=h
    return sum(dp[-1])

if __name__=='__main__':
    for steps, expected in (({1,2,3},7),({1,2,4},21)):
        t=build(steps)
        d=[x.bit_count() for x in t]
        assert d==[7]+[4]*7+[1]
        assert sorted(d)==[1]+[4]*7+[7]
        full=(1<<9)-1
        for i in range(9):
            reach=(1<<i)|t[i]
            for j in range(9):
                if t[i]>>j&1:reach|=t[j]
            assert reach==full
        cuts=[]
        for u in range(1,full):
            es=[(i,j) for i in range(9) if u>>i&1 for j in range(9)
                if not u>>j&1 and t[i]>>j&1]
            if len(es)==1:cuts.append((u,es[0]))
        assert cuts==[(256,(8,0)),(510,(8,0))]
        assert aut(steps)==expected
        print(sorted(steps),d,cuts,'automorphism order',expected,'Hamiltonian paths',heights(t))
