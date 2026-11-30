"""Solve the characteristic-zero fiber systems left by the degree-eight Hensel test."""
from itertools import product
import sympy as sp

t, a, b = sp.symbols('t a b')
s = t**2
N = [-6, 0, 6]


def solve_pairs(c, e):
    w = t**4 + c*s + 1
    n1, n2 = [i-c for i in N if i != c]
    base = (w+n1*s)*(w+n2*s)
    k = n1*n2
    reps = [s, t**3-t, t**3+t, -c*s-2]
    squares = [1, -c-2, 2-c, c*c-4]
    for u, square in zip(reps,squares):
        assert sp.rem(u**2-square*s**2, w,t) == 0
    r, v = [e-i for i in N if i != e]
    found = set()
    for i,j in product(range(4),repeat=2):
        # B+rQ and B+vQ are these two scaled squares.
        left,right = sp.Rational(k,squares[i])*(a*w+reps[i])**2,sp.Rational(k,squares[j])*(b*w+reps[j])**2
        poly=sp.Poly((v*left-r*right-(v-r)*base).expand(),t)
        expr=sp.div(poly.as_expr(),w,t)
        assert expr[1] == 0
        h=sp.Poly(expr[0],t)
        q2=h.nth(4)
        linear=sp.Poly(h.as_expr()-q2*w,t).all_coeffs()
        ans=sp.linsolve(linear,(a,b))
        for av,bv in ans:
            rem=q2.subs({a:av,b:bv})
            free=av.free_symbols|bv.free_symbols
            if not free:
                roots=[{}] if rem==0 else []
            else:
                assert len(free)==1 and rem!=0, (c,e,i,j,av,bv,rem)
                (var,)=free
                roots=[{var:u} for u in sp.polys.polytools.ground_roots(rem,var)]
            for fix in roots:
                aa,bb=av.subs(fix),bv.subs(fix)
                assert not aa.free_symbols and not bb.free_symbols
                q=sp.factor((left.subs(a,aa)-base)/r)
                assert (right.subs(b,bb)-base-v*q).expand()==0
                if not q or sp.degree(sp.gcd(q,base),t)>0 or max(sp.degree(q,t),sp.degree(base,t))!=8:
                    continue
                found.add(q)
    return found


if __name__=='__main__':
    total = 0
    for c,e in product(N,N):
        f=solve_pairs(c,e)
        w = t**4 + c*s + 1
        expected = set()
        if c == 0 and e:
            expected = {sp.factor(sp.Rational(2*e,3)*w*h**4) for h in (1,t)}
        if c == 6 and e:
            expected = {sp.factor(-sp.Rational(e,24)*w*h**4) for h in (t-1,t+1)}
        assert f == expected, (c,e,f,expected)
        total += len(f)
        print(c,e,len(f),sorted(map(str,f)),flush=True)
    assert total == 8
