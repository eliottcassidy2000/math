# All 195 optimal thirteen-adic reflection lifts are rational but not integer

[Euler's reflection theorem](https://github.com/eliottcassidy2000/math/blob/f0dfd4be0df7f3fe334963e35799ca71752abc1e/research/cyclic-thirteen-optimal-two-edge-reflection-lifts.md) identifies exactly 195 two-edge supports and shows that each lifts uniquely at every 13-adic precision. This computes every limiting coefficient and shows that none of the optimal two-edge supports admits a fixed integer lift. It contrasts with the [integral six-edge repair at 3](https://github.com/eliottcassidy2000/math/blob/25fff00e05746fa6d6d3f147208aa529f2ecc677/research/cyclic-thirteen-six-edit-integral-lift-and-exact-support-census.md).

Translate the reflection center to 0. For i=1,…,6 the oriented edge is (i,−i), indices mod 13. Use even vectors e₀, e_i+e_−i and odd vectors e_i−e_−i. The alternating form vanishes on each parity separately, and the cross matrix is
```
2 -2 2 -2 -2 -2
-2 4 -4 0 -4 0
0 -2 0 -4 4 0
0 -4 -2 4 0 4
-4 0 0 2 4 -4
0 0 4 0 -2 4
4 4 0 0 0 -2
```
Adding t_i on (i,−i) subtracts 2t_i from position (i,i) of this 7×6 cross matrix; row 0 is not an edit site. The full rank is twice the cross rank. Thus we need a vector z in the cross kernel. For edits i<j fix z_j=1 and solve the **linear** square system
```
B z + alpha e_i + beta e_j = 0,  z_j=1.
```
The unknowns are the other five coordinates of z and alpha,beta. Then t_i=−alpha/(2 z_i) and t_j=−beta/2. The determinants of these systems are units at 13. The reduction of z is proportional to the odd degree-one kernel vector (1,2,…,6), so z_i is also a unit. In the displayed computation both coefficients are nonzero multiples of 13 in ℤ_(13). This constructs a rank-five cross form over ℚ, since its rank is at most five over ℚ and at least five from the first digit. By uniqueness of the 13-adic repair, these rational values are the limiting coefficients.

| centered edges | t_i | t_j | determinant |
| --- | ---: | ---: | ---: |
| 1,2 | -39/5 | -13 | 864 |
| 1,3 | -13/3 | 39 | 288 |
| 1,4 | 39 | 13/3 | -2592 |
| 1,5 | -39 | 39/5 | 1440 |
| 1,6 | -13/5 | -39 | 288 |
| 2,3 | 39/5 | -39 | -288 |
| 2,4 | -39 | 13/5 | -4320 |
| 2,5 | -39/5 | -39/7 | -2016 |
| 2,6 | -39/7 | -39/5 | 1440 |
| 3,4 | -13/3 | -39 | 288 |
| 3,5 | -13/5 | -39 | -288 |
| 3,6 | -39/5 | -13 | 864 |
| 4,5 | 39/5 | -13 | -864 |
| 4,6 | 39 | 39/5 | -1440 |
| 5,6 | -39/5 | -39/7 | 2016 |

**Integer cost.** Every row has a nonintegral entry a/b in lowest terms, with b∈{3,5,7} and |a|≤39. Thus a fixed integer repair never works at all depths on two edges. For any integer repair modulo 13^e, e≥2, with only two changed entries, its support is one of these translates and its coefficient t agrees with a/b modulo 13^e. Since bt−a is a nonzero multiple of 13^e, the maximum correction magnitude is at least (13^e−39)/7, even when the support may change with e.

Here is a short exact replay for the table; an integer determinant or rational row reduction suffices. The column indices of B in the code below are 0 through 5.

```python
from fractions import Fraction as F
from itertools import combinations
D={1,3,7,8,9,11}
S=lambda i,j: 0 if i%13==j%13 else (1 if (j-i)%13 in D else -1)
B=[[S(i,j)-S(i,-j)+(S(-i,j)-S(-i,-j) if i else 0)
    for j in range(1,7)] for i in range(7)]
for i,j in combinations(range(1,7),2):
    cols=[k for k in range(1,7) if k!=j]
    M=[[F(B[r][k-1]) for k in cols]+[F(r==i),F(r==j),F(-B[r][j-1])]
       for r in range(7)]
    det=F(1)
    for c in range(7):
        r=next(r for r in range(c,7) if M[r][c])
        if r!=c: M[c],M[r]=M[r],M[c]; det=-det
        t=M[c][c]; det*=t; M[c]=[x/t for x in M[c]]
        for r in range(7):
            if r!=c:
                t=M[r][c]; M[r]=[x-t*y for x,y in zip(M[r],M[c])]
    z=M[cols.index(i)][-1]
    u=-M[5][-1]/(2*z); v=-M[6][-1]/2
    assert det.denominator==1 and det.numerator%13
    assert z.numerator%13 and z.denominator%13
    assert u.numerator%13==v.numerator%13==0
    assert max(abs(u.numerator),abs(v.numerator))<=39
    assert any(t.denominator in (3,5,7) for t in (u,v))
    assert all(t.denominator in (1,3,5,7) for t in (u,v))
    print(i,j,u,v,det)
```


## Exact minimum integer height at finite precision

For e≥2 put P=13^e and let H₂(e) be the least possible largest absolute integer correction on an optimal two-edge support. Centering the rational repairs mod P gives the exact formula
```
H₂(e) = (P + c_e)/5,
c_e = 39, −13, −39, 13 respectively for e mod 4 = 0,1,2,3.
```
At e=2 this is 26; at e=3 it is 442. In particular, the weaker denominator-seven lower bound is not the sharp rate.

Exact minimization uses every row of the table and takes the centered representative of each rational coefficient individually. For a reduced coefficient a/b with b>1, let s in {1,…,b−1} solve sP≡−a mod b and put s'=s when s≤(b−1)/2, s'=s−b otherwise. The centered magnitude is |s'P+a|/b. This formula holds for P≥169 because |a|≤39 and every b is odd, so shifting by a/b cannot cross a sign or centering boundary. For an integer coefficient the centered magnitude is |a|. The residues P mod 3,5,7 depend only on e mod 4. On each class every candidate magnitude is therefore affine in P; its intercept has size at most 39 and slopes belong to fractions with denominators 1,3,5,7. Any intersection of two distinct slopes is at P≤78·35=2730. Thus a check of the four classes e=4,5,6,7 (slope and intercept), plus the individual small cases e=2,3, proves the formula for every exponent. The finite check below can be inserted after the earlier loop computes u and v, retaining each pair as a tuple in a list called `pairs`.

```python
def lines(a,P):
    b=a.denominator; n=a.numerator
    if b==1:return (F(0),abs(a))
    s=next(k for k in range(1,b) if (k*P+n)%b==0)
    if 2*s>b:s-=b
    neg=1 if s>0 else -1
    return (F(abs(s),b),F(neg*n,b))
def at(line,P):
    a,b=line
    return a*P+b
for e in range(2,8):
    P=13**e
    v=min(
        (max((lines(t,P) for t in row),key=lambda l:at(l,P)) for row in pairs),
        key=lambda l:at(l,P))
    c=[39,-13,-39,13][e%4]
    assert at(v,P)==F(P+c,5)
    if e>=4:assert v==(F(1,5),F(c,5))
```
