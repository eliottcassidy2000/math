"""Exact arithmetic for the matched K3,3 flow norms and the two elliptic fibres."""
from fractions import Fraction as F
from itertools import permutations, product
from math import gcd, isqrt, lcm


def require(ok, message):
    if not ok:
        raise ArithmeticError(message)


def square_root(q):
    q = F(q)
    num, den = isqrt(q.numerator), isqrt(q.denominator)
    require(F(num*num,den*den) == q, "expected a rational square")
    return F(num,den)


def matrix(d, w):
    """Here w is twice the alternating current."""
    s = sum(d)
    return [[F(d[i]) if i == j else F(d[3-i-j]) - F(s,2) +
             (F(w,2) if (j-i)%3 == 1 else -F(w,2)) for j in range(3)]
            for i in range(3)]


def norms(z):
    require(all(sum(r) == 0 for r in z) and all(sum(c) == 0 for c in zip(*z)),
            "nonzero Kirchhoff boundary")
    diag = sum(z[i][i]**2 for i in range(3))
    return diag, sum(x*x for r in z for x in r)


def addition(p, q, A, B, modulus=None):
    """Affine group law for the explicitly used, nonvertical chords."""
    def divide(a,b):
        return F(a,b) if modulus is None else a*pow(b,-1,modulus)%modulus
    x,y = p
    u,v = q
    m = divide(3*x*x+2*A*x+B,2*y) if p==q else divide(v-y,u-x)
    z = m*m-A-x-u
    t = m*(x-z)-y
    return (z,t) if modulus is None else (z%modulus,t%modulus)


def v2(x):
    def val(n):
        return (n & -n).bit_length()-1
    return val(x.numerator)-val(x.denominator)


def odd_point_triplet(x,h):
    # All odd multiples lie in these same square classes.
    b = square_root(x/54)
    c = square_root((x+54)/54)
    skew = square_root(x-3*(54-h*h))/18
    a = lcm(b.denominator,c.denominator)
    b,c = int(a*b),int(a*c)
    require(gcd(a,b)==1 and a*a+b*b==c*c, "nonprimitive shape")
    d = [-F(2*a,3),-F(a,3), F((-2 if h==5 else 2)*a,3)]
    z = matrix(d,2*skew*a)
    require(all(v.denominator==1 for row in z for v in row),"lost unscaled integrality")
    require(norms(z)==(a*a,b*b),"wrong flow energies")
    return a,b,c


def main():
    # All four-coordinate lattice points in a small box, separate from the normal form.
    for i,j,k,l in product(range(-3,4),repeat=4):
        z=[[i,j,-i-j],[k,l,-k-l],[-i-k,-j-l,i+j+k+l]]
        d=[z[r][r] for r in range(3)]
        w=z[0][1]-z[1][0]
        D,Q=norms(z)
        require(matrix(d,w)==z and 2*Q==6*D-sum(d)**2+3*w*w,"normal form")
    for r in (1,2,3):
        d=[r+3 if j<r else r for j in range(3)]
        _,Q=norms(matrix(d,0))
        require(9*sum(x*x for x in d[:r])==(3+r)*Q,"partial bonus extremum")

    witness=matrix((-2,-1,-2),1)
    squares=set()
    for p in permutations(range(3)):
        odd=tuple((i,j) for i in range(3) for j in range(3) if witness[p[i]][p[j]]%2)
        require(len(odd)==4 and sum(i==j for i,j in odd)==1,"parity pentagon")
        squares.add(odd)
    require(len(squares)==6,"six square placements")
    require(matrix((-10,-5,10),89)==[[-10,57,-47],[-32,-5,37],[42,-52,10]],
            "spectral 57 witness")

    for h,anchor in [(5,(F(96),F(360))), (1,(F(75264,25),F(20274912,125)))]:
        e=3*(54-h*h)
        A,B=54-e,-54*e
        x,y=anchor
        require(y*y==x*(x+54)*(x-e),"anchor outside elliptic curve")
        twice=addition(anchor,anchor,A,B)
        require(v2(twice[0])==(-6 if h==5 else -10),"duplication denominator")
        double=twice
        for _ in range(4):
            next_double=addition(double,double,A,B)
            require(v2(next_double[0])==v2(double[0])-2,"doubling valuation")
            double=next_double
        odd=anchor
        for index in range(1,10,2):
            triple=odd_point_triplet(odd[0],h)
            if index<=3:
                print("trace numerator",h,"multiple",index,"primitive triple",triple)
            if h==5 and index==3:
                require(triple==(1331787,2703316,3013565),"first new shape")
            odd=addition(odd,twice,A,B)

    p=(47,17)
    observed=[]
    for _ in range(6):
        observed.append(p)
        twice=addition(p,p,-33,-4698,49)
        four=addition(twice,twice,-33,-4698,49)
        p=addition(p,four,-33,-4698,49)
    require(observed==[(47,17),(40,11),(26,31),(47,32),(40,38),(26,18)] and
            p==observed[0],"mod-49 quintuple cycle")
    print("2,401 lattice forms; three sharp partial bonuses; six parity pentagons; both elliptic fibres and the mod-49 cycle verified")


if __name__=="__main__":
    main()
