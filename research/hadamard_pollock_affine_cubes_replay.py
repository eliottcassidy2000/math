"""Exact coefficient and density replay for the affine Pollock cube atlas."""
from math import lcm, isqrt
rows = [[3,1,[1,1,2,3,5],[0,0,1,0,2]],[3,2,[1,1,2,3,5],[1,1,1,3,3]],[4,2,[2,2,3,5,6],[0,0,1,3,3]],[9,0,[1,3,5,5,16],[0,0,-1,1,0]],[11,4,[1,1,5,10,19],[1,1,3,3,7]],[11,7,[1,1,5,10,19],[0,0,2,7,12]],[17,0,[1,1,3,24,25],[-3,3,0,0,0]],[17,8,[1,4,6,13,30],[1,1,2,7,14]],[17,9,[1,4,6,13,30],[0,3,4,6,16]],[17,5,[7,7,10,23,25],[2,2,3,6,8]],[17,12,[7,7,10,23,25],[5,5,7,17,17]],[57,15,[21,62,73,78,0],[6,16,20,20,1]],[57,42,[21,62,73,78,0],[15,46,53,58,1]]]
for d,r,A,B in rows:
    assert sum(a**3 for a in A) == 6*d**3
    assert sum(a*a*b for a,b in zip(A,B)) == 6*d*d*r
    assert sum(a*(3*b*b-1) for a,b in zip(A,B)) == 18*d*r*r
    assert sum(b**3-b for b in B) == 6*r**3
    assert all((a>0 and 5*a+b>=2) or (a==0 and b==1) for a,b in zip(A,B))
main = [(d,r) for d,r,_,_ in rows if d!=57]
M = lcm(*(d for d,r in main))
assert 187*sum(any(x%d==r for d,r in main) for x in range(M))==169*M

def F(x):
    return (x**3-x)//6

assert sum(map(F,(13,14,19,24,25))) == 19**3
assert (19**2+5)//6 == 5**2+6**2 == 61
assert (11**2+5)//6 == 21
assert not any(a*a+isqrt(21-a*a)**2==21 for a in range(5))
for p in (5,7,11,13,17,19,23,29,31):
    m=(p*p+5)//6
    expected=any(u*u+isqrt(m-u*u)**2==m for u in range(isqrt(m)+1))
    ys=[F(i) for i in range(2,4*p)]
    feasible=False
    for a in range(2,4*p-5):
        for b in range(a,4*p-a-3):
            for c in range(b,4*p-a-b-1):
                d=4*p-a-b-c
                if d>=c and sum(map(F,(a,b,c,d,p)))==p**3:
                    feasible=True
    assert expected==feasible
print(len(rows), M, "checks passed")
