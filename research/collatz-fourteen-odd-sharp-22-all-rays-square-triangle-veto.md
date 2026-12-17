# All marked rays of the 14-odd, 22-step repair

At the [14-odd second cooling](https://github.com/eliottcassidy2000/math/blob/9418e7ff7e2c937d4c9fb3da2a4a9eeaf7dc7a44/research/collatz-fourteen-odd-second-cooling-sharp-22-double-square.md), the shortest fresh smaller square rival preserving a raw square chord takes 22 inverse moves. **Only** the word O E O^15 E O O E O works at length 22. Its norm has **four distinct marked Pell rays**, with one exponent residue mod 9216 on each. The [extra-mark veto on the displayed ray](https://github.com/eliottcassidy2000/math/blob/3f99ee06da679bb8131e3719fc0d2ca9a3431cfa/research/collatz-fourteen-odd-22-ray-square-sum-third-vertex-veto.md) extends to all four: there is no square-sum triangle. On the three-halving half, the remaining terminal raw chord fails too, but the decisive prime depends on the ray. This is a classification at the shortest reverse length, not for longer words.

## Ray count and extra marks

Use the norm X²−14545515Y²=2656586365 and X=2048c, Y=9r, for chord root c and rival root r. Sort the positive representatives from the exact generalized Pell solver by X, and name the first and third A and B. Their conjugates provide the other two rays. The second and fourth positive representatives from the solver are ε times the conjugates of B and A, respectively, so do not count them again. Representatives normalized to √N≤X+Y√d<ε√N are distinct. For A+, A−, B+, B− respectively the admissible exponents mod 9216 are 2684, 6532, 3057 and 6159.

For seed n, second cooling y, and square rival z=r², the following table gives frozen nonsquares (p : residue) along those rays. A+ and A− agree in this table, as do B+ and B−. The last two marks are at y/2 and are only assertions about the actual continuation when y is even, i.e. in the three-halving branch.
```
mark             A family      B family
n+z              11 : 2        11 : 7
y+z               7 : 6         7 : 6
n−z               7 : 3         7 : 3
y−z              11 : 7        11 : 7
y/2              11 : 6        17 : 11
n+y/2            17 : 10       13 : 5
```
There is a simpler, phase-independent control for the triangle: n≡15 mod16, z is an odd square, and y≡c²+1 mod16, so y+z cannot itself be a square modulo 16. The n+z obstruction in the table is stronger: that sum does pass mod16 on part of the family, but it does not survive the common marked orbit modulo 11.

The total number of distinct seeds ≤T with a shortest square repair in this branch is log(T)/(4608 log ε)+O(1): on each of four rays n grows quadratically in the chord root, which grows by ε^9216 per accepted step. Exactly half of the leading logarithmic count lies on each exact cooling length two and three. The stride toggles the parity of c, and c even gives exactly two halvings while c odd gives exactly three by the formula u=(4c²+5)/4848505 evaluated mod16. These counts are over the Pell family, not densities of all seeds.

## Replay

For uniqueness, use the affine audit of the [22-step result](https://github.com/eliottcassidy2000/math/blob/9418e7ff7e2c937d4c9fb3da2a4a9eeaf7dc7a44/research/collatz-fourteen-odd-second-cooling-sharp-22-double-square.md) with suffix length 20 and up to three extra E moves. Four extra E moves are too high using the same relaxed bound, since 2^20·3^13>(2^14+15)·3^16. With the same five moduli the survivors through length 22 give these (length, squarefree norm parameter, norm) triples:
```
18 4848505 72399895
19 29091030 435054730
20 14545515 333236125
21 9697010 2002038190
22 4848505 5885690695
22 14545515 2656586365
22 4848505 1696582375
22 14545515 2423858125
22 4848505 1114761775
```
Only (14545515,2656586365) has any reduced solutions. To reproduce the whole ray and residue check:
```python
from sympy.solvers.diophantine.diophantine import diop_DN
d=14545515; N=2656586365; D=4848505; P=9216
for dd,nn in [(4848505,72399895),(29091030,435054730),
 (14545515,333236125),(9697010,2002038190),(4848505,5885690695),
 (4848505,1696582375),(14545515,2423858125),(4848505,1114761775)]:
    assert not diop_DN(dd,nn)
R=sorted(diop_DN(d,N)); assert len(R)==4
E=tuple(diop_DN(d,1)[0])
def mul(a,b,m=None):
    x,y=a; X,Y=b
    z=x*X+d*y*Y,x*Y+y*X
    return z if m is None else tuple(t%m for t in z)
def power(k,m):
    v=(1,0);e=E
    while k:
        if k&1:v=mul(v,e,m)
        e=mul(e,e,m);k>>=1
    return v
def conj(B):return B[0],-B[1]
assert R[1]==mul(conj(R[2]),E) and R[3]==mul(conj(R[0]),E)
AB=[R[0],R[2]]
reps=[AB[0],mul(conj(AB[0]),E),AB[1],mul(conj(AB[1]),E)]
assert len(set(reps))==4
assert all(z[1]>=0 and mul(z,conj(E))[1]<0 for z in reps)
expected=[
 [(11,2),(7,6),(7,3),(11,7),(11,6),(17,10)],
 [(11,7),(7,6),(7,3),(11,7),(17,11),(13,5)]]
for i in [0,1]:
 for B,k in [(AB[i],[2684,3057][i]),(conj(AB[i]),[6532,6159][i])]:
    M=18432; z=tuple(w%M for w in B); start=z; hits=[]
    for j in range(P):
        if z[0]%2048==0 and z[1]%9==0:hits.append(j)
        z=mul(z,E,M)
    assert z==start and hits==[k]
    for j,(p,v) in enumerate(expected[i]):
        assert power(P,p)==(1,0)
        X,Y=mul(B,power(k,p),p)
        c=X*pow(2048,-1,p)%p;r=Y*pow(9,-1,p)%p
        u=(4*c*c+5)*pow(D,-1,p)%p
        n=(16384*u-1)%p;y=(c*c-n)%p;z=r*r%p;t=y*pow(2,-1,p)%p
        assert [n+z,y+z,n-z,y-z,t,n+t][j]%p==v
        assert v not in {u*u%p for u in range(p)}
```

This uses the [shared-root phase archive](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/tournament-shared-root-phase-rank.md) to keep all square tests on one seed, [Pell reflection relations](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/pell-short-reflection-relations-and-disjoint-dyadic-banks.md) to avoid counting conjugate descriptions twice, and [first-join versus first-drop frontiers](https://github.com/eliottcassidy2000/abstract-structures/blob/main/concepts/guarded-computation/first-drop-first-join-ferrers-frontiers.md) to avoid treating a terminal vertex as the original square-chord address.
