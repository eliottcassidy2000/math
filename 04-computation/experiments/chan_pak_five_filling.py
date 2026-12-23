"""Read the 253 triples from chan_pak_five_catalog.cpp on stdin."""
from fractions import Fraction
from itertools import combinations
from math import gcd
import sys

from chan_pak_prescribed_answer import read_code, strong
from chan_pak_independent_movers import slots


SEEDS = [
    ((2393,38272,317403), "101010111110110110010111111101101111",
                         "110101111101100111010110011111110111"),
    ((2419,38348,317337), "101011101110011110011111111101100101",
                         "111100101101011110111111101101101111"),
    ((1435,26396,239889), "111000011111111111110111101101111111",
                         "110111111101101111100101101011111111"),
    ((1605,27216,239199), "101001011111101111011111101111111101",
                         "111111001111101110111110111111111110"),
]


def R(x):
    s = 0
    while x:
        x, a = divmod(x,2)
        s += a*(x+x%2)
    return s


def rule(x):
    r = R(x)
    S,T,U = -1-r-3*x-x%2, 3-r+3*x, 2*x
    g = 2*gcd(S+2*T+3*U, S+8*T+27*U, S+32*T+243*U)
    return S,T,U,g


def height(l, x):
    S,T,U,_ = rule(x)
    h,k,t = l
    return h*S+k*T+t*U


def row(l):
    h,k,t = l
    return -3*h+3*k+2*t, h+k, -h+3*k, -h


def advance(y,d,b,k):
    return (y<<(d*k)) + b*((1<<(d*k))-1)//((1<<d)-1)


def test_lower(p):
    for (h,k,t),lo,hi in SEEDS:
        assert (h,k,t) in p
        for j,w in enumerate([lo,hi]):
            a = read_code(9,w)
            assert strong(a) and slots(a) == (h,k,t+240*j)
    for y,d,b,k,e,i,L in [(38,8,180,3,2,0,30), (54,8,180,6,-10,0,54),
                           (555,10,713,90,-50,2,910)]:
        x = advance(y,d,b,k)
        l,m = SEEDS[i][0], SEEDS[i+1][0]
        assert height(l,x)-height(m,x)==e and rule(x)[3]==abs(e)
        assert x.bit_length()==L
        print("seed",y,"width",L,"motion",e,"mod 25", x%25,R(x)%25)
        for z in range(y,y+50,2):
            zz = advance(z,d,b,5 if d==8 else 2)
            assert not (zz-z)%25 and not (R(zz)-R(z))%25


def test_upper(p):
    tiny, interior = set(), {}
    max_bound = 0
    for l,m in combinations(sorted(p),2):
        A,B,C,D = (i-j for i,j in zip(row(l),row(m)))
        assert A or B
        for a in (0,1):
            for e in (2,-2,10,-10,50,-50):
                if (e-C-a*(A+D))%(2*gcd(A,B)):
                    continue
                if B and 0<=Fraction(A,B)<=1:
                    interior[A,B] = (C,D)
                    continue
                limit = abs(e-C-D*a)//min(abs(A),abs(A-B))
                max_bound = max(max_bound,limit)
                for x in range(1,limit+1):
                    if x%2==a and A*x-B*R(x)+C+D*a==e and rule(x)[3]==abs(e):
                        tiny.add(x)
    assert tiny=={1} and max_bound==32
    print("outside slopes",tiny,"bound",max_bound)
    assert interior=={(-18,-102):(-202,26),(-570,-990):(-2290,170),
                      (-162,-822):(-1946,130)}
    for (A,B),d,b,j in [((-18,-102),8,180,180),((-570,-990),10,713,1500),
                          ((-162,-822),68,219816412796187037260,8148)]:
        rev = int(f"{b:0{d}b}"[::-1],2)
        assert rev*B == ((1<<d)-1)*A
        assert A*b-B*(R(b)+b%2)==-j
        print("period",d,"slope",Fraction(A,B),"drop",j)


if __name__=="__main__":
    triples={tuple(map(int,line.split())) for line in sys.stdin}
    assert len(triples)==253
    test_lower(triples)
    test_upper(triples)
