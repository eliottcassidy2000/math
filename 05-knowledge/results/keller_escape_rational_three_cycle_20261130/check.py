import sympy as S
x,y,z,A,B,s,u,w,d=S.symbols("x y z A B s u w d",nonzero=True)
G=2-3*x*y-x*x*z
U=1+x*y
F=(U**3*z+y*y*U*(4+3*x*y),y+3*x*U**2*z+3*x*y*y*(4+3*x*y),x*G)
def sub(pt):return tuple(S.factor(f.subs(dict(zip([x,y,z],pt)),simultaneous=True)) for f in F)
assert sub((s,-1/s,5/s**2))==(0,2/s,0)
assert sub((-s,2/s,8/s**2))==(0,2/s,0)
assert sub((0,B,A-4*B**2))==(A,B,0)
o=sub((x,B/4-3/(2*x),13/(2*x*x)-3*B/(4*x)))
assert S.factor(o[0]-(B**2-4/x**2)/16)==0 and o[1:]==(B,0)
P=(3*u*u-u-2)/2
phi=(6*u-1)/4
assert S.expand(phi.subs(u,P)-phi**2+S.Rational(29,16))==0
assert tuple(P.subs(u,a) for a in [1,0,-1])==(0,-1,1)
assert S.factor(S.prod(S.diff(P,u).subs(u,a) for a in [1,0,-1]))==S.Rational(35,8)
c=w**3-2*w*w+(S.Rational(4,3)-d*d)*w-2*(S.Rational(4,27)-d*d/3)
assert S.expand(c.subs(w,u+S.Rational(2,3))-(u**3-d*d*u))==0
assert tuple(S.factor(S.diff(c,w).subs(w,S.Rational(2,3)+k*d)/2) for k in [-1,0,1])==(d*d,-d*d/2,d*d)
print("Both escaping branches and the retained sheet verified.")
print("Plane fibre equation, exact AP conjugacy, 35/8 multiplier, and nonzero-third-coordinate AP locus verified.")
