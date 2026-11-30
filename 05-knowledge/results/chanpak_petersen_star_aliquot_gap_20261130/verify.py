from collections import Counter, defaultdict
from itertools import combinations, permutations


def census(n):
    free=[(i,j) for i,j in combinations(range(n),2)
          if j-i!=1 and (i,j)!=(0,n-1)]
    masks={}
    for k in (3,5):
        masks[k]=[(set(S), ((S[0],)+p)) for S in combinations(range(n),k)
                  for p in permutations(S[1:])]
    out=Counter()
    for mask in range(1<<len(free)):
        A={(i,i+1) for i in range(n-1)}|{(n-1,0)}
        A|={(j,i) if mask>>b&1 else (i,j) for b,(i,j) in enumerate(free)}
        sig={}
        for k,rotations in masks.items():
            sig[k]=[S for S,p in rotations if all((i,j) in A for i,j in zip(p,p[1:]+p[:1]))]
        out[len(sig[3]), len(sig[5]), sum(not a&b for a,b in combinations(sig[3],2))]+=1
    return out


def arc_masks(n, mask):
    a=[0]*n
    for b,(i,j) in enumerate(combinations(range(n),2)):
        if mask>>b&1: a[j] |= 1<<i
        else:         a[i] |= 1<<j
    return a


def ham(a):
    n=len(a)
    d=[[0]*n for s in range(1<<n)]
    for i in range(n): d[1<<i][i]=1
    for s,T in enumerate(d):
        for i,k in enumerate(T):
            if not k: continue
            rem=a[i]&~s
            while rem:
                b=rem&-rem
                rem-=b
                d[s|b][b.bit_length()-1]+=k
    return sum(d[-1])


def apex(word):
    n=len(word)
    a=[((1<<n)-(1<<(i+1))) + ((1<<n) if bit=='0' else 0)
       for i,bit in enumerate(word)]
    return a+[sum(1<<i for i,bit in enumerate(word) if bit=='1')]


def word_count(word):
    h,p,last=1,0,0
    for c in word:
        bit=int(c)
        if not bit: h+=p+last
        p=2*p+bit
        last=bit
    return h


def main():
    for n,expected in [(3,{3}), (4,{5}), (5,{9,11,13,15})]:
        s=census(n)
        assert {1+2*(t+u+2*p) for t,u,p in s}==expected
    s=census(6)
    rows={}
    for t,u,p in s:
        if t+u<=10:
            rows.setdefault(t+u,set()).add(p)
    assert rows=={6:{1},7:{0},8:{0},9:{0,1},10:{2}}
    assert all(t+u+2*p!=10 for t,u,p in s)
    for a,expected in [(1,0),(2,0),(3,0),(4,0),(5,2),(6,0),(7,2),
                       (8,2),(9,0),(10,2),(11,0),(12,6)]:
        h=7*(2**a-1)
        words=[]
        for n in range(2,a+5):
            for x in range(2**(n-2)):
                middle=format(x,'0'+str(n-2)+'b') if n>2 else ''
                w='1'+middle+'0'
                if word_count(w)==h: words.append(w)
        assert len(words)==expected,(a,words)
        if a in (5,7):
            assert all(ham(apex(w))==h for w in words)
            print(a,h,words)
    assert ham(arc_masks(7,894131))==49
    assert ham(arc_masks(7,324274))==105
    assert ham(arc_masks(8,101879257))==641
    assert ham(apex('11100000'))==219  # (2^3−1)(2^5−1)+2
    for q,entries in [(5,(20,640,490)),(55,(2970,95040,65890))]:
        R=q*(q-1)
        assert (R,32*R,2*(5*q+11*R))==entries
    print('Cycle signature, apex screen and exact-count receipts pass.')


if __name__=='__main__':
    main()
