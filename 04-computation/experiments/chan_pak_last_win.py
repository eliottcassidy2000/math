"""Last-win differences, exact sevenfold families and first forced divisors."""
from math import isqrt
from chan_pak_two_apex_23_61 import transfer
from chan_pak_splice_direct_dp import board, paths


def P(x):
    return P(x//2) + (x%2)*(x//2+(x//2)%2) if x else 0


def T(w):
    return 5 + 9*w - w%2 - 3*P(w)


def words(w,b):
    cells = tuple(2*int(c) for c in bin(w)[2:])+(2*b+1,)
    return cells,tuple(2*(x&1)+(x>>1) for x in cells)


def check(w,b):
    a = w%2
    alpha = (1-P(w)-w-a-b*(w+a+2),2*w+2-P(w)+b*(1-w),2*w)
    beta = tuple(x+y for x,y in zip(alpha,(a-w,2*w+b-1,0)))
    def scalar(triple):
        return sum(i*j for i,j in zip(triple,(1,2,3)))
    for word,tr in zip(words(w,b),(alpha,beta)):
        assert transfer(word)[1:]==tr
        if w<=31:
            assert paths(board(word,(0,))) == scalar(tr)
    lower,upper = scalar(alpha),scalar(beta)
    assert lower==T(w)-b*(3*w+a)
    assert upper==T(w)+(1-b)*(3*w+a-2)
    return lower,upper


def prime(x):
    return x>=2 and all(x%k for k in range(2,isqrt(x)+1))


def main():
    for x in range(1,4097):
        q,r = divmod(x+1,3)
        low,high = check(2*q+r//2,r%2)
        assert high-low==2*x and high<=8*x+11
        if x in (23,61,161,427):
            print("half gap",x,low,high)
    for i in (13,92,4,20,22,427,2989):
        print("P",i,P(i))
    for a,b,c,d,m,A,C in [(13,4,92,20,3,897,17),
                          (427,22,2989,22,5,106323,-883),
                          (427,20,2989,20,5,116571,-883)]:
        first = 3 if m==3 else 1
        for e in (*range(first,32),61,128):
            w = (a<<(e+m))+b
            z = (c<<(e+m))+d
            x = (A<<e)+C
            assert check(w,0)[0]==x and check(z,0)[0]==7*x
        print("prime examples",A,C,[(e,(A<<e)+C) for e in range(3,13) if prime((A<<e)+C)])
    for p,order,residue in [(7,3,2),(61,60,34)]:
        assert pow(2,order,p)==1 and all(pow(2,j,p)!=1 for j in range(1,order))
        assert [i for i in range(order) if ((897<<i)+17)%p==0]==[residue]
        assert pow(2,order,p*p)!=1
    for A in (106323,116571):
        for e in range(33):
            assert all(((A<<e)-883)%p!=0 for p in (7,23,61))
    print("First divisor periods pass")


if __name__ == "__main__":
    main()
