"""Enumerate the cap-three forced prefixes ending in LL, up to reflection."""

from itertools import product

def permitted(w):
    for i in range(1,len(w)):
        c=w[i]
        if w[i-1]!=c:
            continue
        pre=w[:i-1]
        opposite='L' if c=='R' else 'R'
        if pre.count(c)>1+len(pre)-len(pre.rstrip(opposite)):
            return False
    return True

def realize(w):
    # After a prefix of the moves, the marked position and both
    # neighbors need just one fresh top site on the preceding side.
    states=[[1]]
    for j,c in enumerate(w):
        new=[]
        for s in states:
            for a in product(range(4),repeat=1 if j else 2):
                x=list(a[:1])+s+list(a[1:]) if not j else (
                    list(a)+s if w[j-1]=='L' else s+list(a))
                r=x
                for _ in range(j):
                    r=[abs(p-q) for p,q in zip(r,r[1:])]
                assert len(r)==3 and r[1]==1
                if c=='L' and r[0]==0 and r[2]>0 or c=='R' and r[2]==0 and r[0]>0:
                    new.append(x)
        states=new
    return states

if __name__=='__main__':
    for n in range(9,14):
        words=[''.join(x)+'LL' for x in product('LR',repeat=n-2)
               if permitted(''.join(x)+'LL')]
        feasible={w:rows for w in words if (rows:=realize(w))}
        print(n,words,feasible)
        assert len(words) == {9: 9, 10: 4}.get(n, 0)
        expected = {"RRLLLRRLL": [[a,3,0,1,2,1,0,0,3,0,3] for a in (1,3)]}
        assert feasible == (expected if n == 9 else {})
