"""Finite factors in the exact generator-count asymptotic."""
from fractions import Fraction as Q
from math import gcd
from chan_pak_prescribed_answer import read_code, strong
from chan_pak_independent_movers import slots


def cost(x):
    s = 0
    while x:
        x,a = divmod(x,2)
        s += a*(x+x%2)
    return s


def check_last():
    for (h,k,z),lo,hi in [
        ((1055,21292,205053), "110000111111101111100111111111111111",
                             "101011111110111110100110111101111111"),
        ((1185,21984,204291), "111101011110110101111111111111011111",
                             "110110111101110111101111111101111111")]:
        for j,code in enumerate([lo,hi]):
            t = read_code(9,code)
            assert strong(t) and slots(t)==(h,k,z+240*j)


def main():
    check_last()
    constants = {2:Q(),10:Q(),50:Q()}
    for A,B,C,F,d,b,J,p,expected in [
        (-18,-102,-202,26,8,180,180,5,{2:15,-10:75}),
        (-570,-990,-2290,170,10,713,1500,2,{-50:625}),
        (-162,-822,-1946,130,68,219816412796187037260,8148,25,{-2:679,10:3395})]:
        a, r, w = b%2, int(f"{b:0{d}b}"[::-1],2), cost(b)
        mod = p*J
        G = gcd(mod,100*A,100*B)
        # Check a full period on the unrestricted residues with fixed parity a.
        for y in range(25):
            for h in range(25):
                x,v = y,h
                for _ in range(p):
                    x,v = ((1<<d)*x+b)%25, (v+r*x+w+a)%25
                assert (x,v)==(y,h)
        for e in (2,-2,10,-10,50,-50):
            prob = Q(1,expected[e]) if e in expected else Q()
            for t in range(4):
                n = 0
                for y in range(t,100,4):
                    for h in range(0,100,2):
                        W = A*y-B*h+C+F*a-B*(t%2-a)-e
                        x,v = y,h
                        for k in range(1,p+1):
                            x,v = ((1<<d)*x+b)%25, (v+r*x+w+(t%2 if k==1 else a))%25
                            if (W-J*k)%G:
                                continue
                            nu = 2 if a and x==5 and v==8 else int(
                                (x-a+1)%5==0 and (v-2-a)%5==0)
                            if 2*5**nu == abs(e):
                                n += 1
                assert Q(n*G,25*50*mod) == prob
            if prob:
                print("period length",d,"shift",e,"probability",prob)
                constants[abs(e)] += prob*J/abs(B)
    assert constants == {2:Q(308,2329),10:Q(308,11645),50:Q(2,825)}
    print("coefficients of log X",constants)


if __name__=="__main__":
    main()
