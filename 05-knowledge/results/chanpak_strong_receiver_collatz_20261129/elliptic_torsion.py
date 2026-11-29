"""Exact rotational tournament census for the order-seven rational point (0,0)."""
from fractions import Fraction as F
from itertools import permutations

# y^2 - xy - 4y = x^3 - 4x^2
a1,a2,a3,a4,a6 = -1,-4,-4,0,0


def plus(P,Q):
    if P is None:
        return Q
    if Q is None:
        return P
    x,y=P
    u,v=Q
    if x==u and y+v+a1*x+a3==0:
        return None
    if x==u:
        slope=(3*x*x+2*a2*x+a4-a1*y)/(2*y+a1*x+a3)
    else:
        slope=(v-y)/(u-x)
    intercept=y-slope*x
    nx=slope*slope+a1*slope-a2-x-u
    return nx,-(slope+a1)*nx-intercept-a3


def census(steps):
    paths=cycles=aut=0
    def arc(i,j):
        return (j-i)%7 in steps
    for p in permutations(range(7)):
        if all(arc(x,y) for x,y in zip(p,p[1:])):
            paths+=1
            cycles+=arc(p[-1],p[0])
        aut+=all(arc(x,y)==arc(p[x],p[y]) for x in range(7) for y in range(x))
    return paths,cycles//7,aut


if __name__=='__main__':
    P=(F(0),F(0))
    points=[None]
    for k in range(7):
        points.append(plus(points[-1],P))
    assert len(set(points[:-1]))==7 and points[7] is None
    signs=[int(2*y+a1*x+a3) for x,y in points[1:7]]
    assert signs==[-4,8,-2,2,-8,4]
    for p in (11,23):
        steps={k for k,w in enumerate(signs,1) if pow(w%p,(p-1)//2,p)==1}
        print('prime',p,'steps',sorted(steps),'paths, cycles, automorphisms',census(steps))
