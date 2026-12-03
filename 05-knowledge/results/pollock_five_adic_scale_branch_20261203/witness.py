from math import gcd,prod
V=[
 ((29,33,49),(5,76,104,174),((-8,6,-4,0),(-4,-8,-4,6),(-8,-4,10,-4))),
 ((29,33,49),(17,82,98,174),((-4,8,-6,0),(-4,4,8,-6),(-12,-6,0,4))),
 ((33,37,41),(29,70,132,164),((-8,8,0,-2),(-4,-2,-8,8),(-8,-8,6,0))),
 ((33,37,41),(53,82,132,152),((-4,10,0,-4),(-8,-4,8,-2),(-8,0,-6,8))),
]
def dot(a,b):return sum(x*y for x,y in zip(a,b))
for abc,r,rows in V:
 assert dot(r,r)==prod(abc)
 assert gcd(*(2*x for x in r),sum(r))==1
 for i,v in enumerate(rows):
  assert all((x-v[0])%2==0 for x in v)
  assert dot(v,r)==0 and dot(v,v)==4*abc[i]
  assert all(dot(v,u)==0 for u in rows[:i])
print("4 primitive orthogonal lattice bases")
