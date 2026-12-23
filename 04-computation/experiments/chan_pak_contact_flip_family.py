"""Single-contact neighbours with an arbitrary one-apex prefix and exact septuples."""
from fractions import Fraction
from itertools import product
from math import isqrt
from chan_pak_last_win import P
from chan_pak_splice_direct_dp import board, paths
from chan_pak_two_apex_23_61 import transfer


def G(x):
    return 175+209*x-15*P(x)-15*(x & 1)


def digits(x):
    return tuple(map(int,bin(x)[2:]))


def prime(x):
    return x >= 2 and (x == 2 or (x%2 and all(x%k for k in range(3,isqrt(x)+1,2))))


def height(x,z):
    w=digits(x)+(1,2,1,3-z,2,1)
    return transfer(w)[0]


def two_runs():
    def R(x):
        return Fraction(int(bin(x)[2:][::-1],2),1<<x.bit_length())

    def Q(x):
        return 7*P(x)-P(7*x)

    for z,r,s,u,v,k0,I0,J,t in [
        (0,1900352,15735,3267,870,16,-414335,-18984961875,10),
        (2,924976,11625,1787,1347,15,-549015,-20089611555,11)]:
        assert max(7*u,v)<2**(k0-1)
        assert 5*(Q(r)+Q(u)+6*P(s))==2*(G(v)+z)
        assert 35*r*(R(u)-R(7*u))==2*s*(209-15*R(v))
        assert I0==G(v)+z-15*(P(s)+P(r)+P(u))
        assert J%2 and Fraction(J,1<<t)==s*(209-15*R(v))-15*r*R(u)
        for k in (k0,k0+1,23,61):
            a,b=(r<<k)+u,(s<<k)+v
            assert G(b)+z-15*P(a)==I0+(J<<(k-t))
            for e in (1,k,2*k):
                p=G((a<<(b.bit_length()+e))+b)+z
                if e>=k:
                    assert (p-I0) & -(p-I0)==1<<(k-t)
                for q in (1,7):
                    x=(q*a<<(b.bit_length()+e))+b
                    assert height(x,z)==q*p
                    assert height(x,2-z)==q*p+2-2*z
    print("Both two-run families verified")


def main():
    two_runs()
    # The independent adjacency counts determine the four prefix coefficients.
    tails=[(2,1,1,2,1),(2,1,3,2,1)]
    data=[(75,71),(177,175),(299,295),(371,369)]
    for pre,expected in zip(product((0,1),repeat=2),data):
        assert tuple(paths(board(pre+w,())) for w in tails)==expected
    for n in range(9):
        for pre in product((0,1),repeat=n):
            x=sum(j<<k for k,j in enumerate(reversed(pre)))
            for z in (0,2):
                assert transfer(pre+(1,)+tails[1-z//2])[0]==G(x)+z
    examples=[
        (45299,645,0,14,9256442959,-420635,151657561019621),
        (117599,3897,2,2,96242904001,-949485,384970666519)]
    for a,b,z,e0,s,c,p0 in examples:
        m=b.bit_length()
        rev=int(bin(b)[2:][::-1],2)
        assert 15*(7*P(a)-P(7*a))==6*(G(b)+z)
        assert s==a*(209*2**m-15*rev)
        assert c==G(b)+z-15*P(a)
        for e in list(range(1,21))+[23,61,128]:
            p=(s<<e)+c
            for q in (1,7):
                x=(q*a<<(m+e))+b
                assert height(x,z)==G(x)+z==q*p
                assert height(x,2-z)==q*p+2-2*z
        d=2-2*z
        assert p0==(s<<e0)+c
        triple=(p0,p0+d,7*p0+d)
        assert all(map(prime,triple))
        print('Trial-division primes',*triple)


if __name__=='__main__':
    main()
