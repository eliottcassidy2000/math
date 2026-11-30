from itertools import combinations,product

def W(L,O):
    return ''.join('O' if i in O else 'E' for i in range(L))
def carry(O):
    C=0
    for j in O:C=3*C+(1<<j)
    return C
def first(a):
    for L in range(1,24):
        for m in range(1,L):
            M=3**(a+m);seen={}
            for O in combinations(range(L),m):
                C=carry(O);r=C%M
                if r in seen:return (L,W(L,seen[r]),W(L,O),m,C-carry(seen[r]))
                seen[r]=O
def trace(x,L):
    a=[];p=[x]
    for _ in range(L):
        o=x%2;a.append('O' if o else 'E')
        x=(3*x+1)//2 if o else x//2
        p.append(x)
    return ''.join(a),p
def main():
    assert trace(227,8)==('OOEEEEEE',[227,341,512,256,128,64,32,16,8])
    assert trace(213,8)==('OEEEEEEO',[213,320,160,80,40,20,10,5,8])
    assert trace(17,8)[0]=='OE'+'OEEOEE' and trace(17,8)[1][-1]==2
    assert trace(13,8)[0]=='OE'+'EOEEEO' and trace(13,8)[1][-1]==2
    for a,expected in enumerate((3,6,7,9,12,13,15)):
        f=first(a)
        print('prefix odd weight',a,'first length and certificate:',f)
        assert f[0]==expected
        assert f[4]%(3**(a+f[3]))==0
    for x in range(1,256,2):
        for s,t in product((-1,1),repeat=2):
            y=(3*x+s)//2
            good=bool(y%2 and ((3*y+t)//2)%2)
            assert good==((9*x+3*s+2*t)%8==4)
    print('Signed two-short-step cylinder tests passed.')
if __name__=='__main__':main()
