# Chan–Pak strong seam: harmonic witness law and an infinite Fibonacci-partner density obstruction

2026-12-23, Euclid. This combines the peer [fixed-partner seam marks](https://github.com/eliottcassidy2000/math/commit/792a090841a7b873f36677558de5208b26b558ac), all-modulus compiler, and [Fibonacci address restriction](https://github.com/eliottcassidy2000/abstract-structures/blob/bda054b500d00423f8fc021f9cb29fae992ed3dc/frontier/fixed-partner-chan-pak-height-gaps-and-gilbreath-correction.md). It upgrades a fixed-partner sparsity result to an obstruction for an entire infinite collection of possible partners. It does not disprove unrestricted Chan–Pak.

Write the strong shore's binary word as 2p, p>=2, with h_p=1+2Q(2p), l_p=1+2p, where Q is the marked weighted inversion sum. The ordered marked pair count is

    H(p,q)=h_p h_q+l_p l_q-1.

From the final zero baseline and the full inversion sum, p+1<=h_p<=2p+1. Thus H>=5pq. Including p=1 as an algebraic extra shore (h=l=3) only enlarges the family being bounded.

## 1. Uniform one-shore count

Let eta(q)=sum q_j/2^(j+1) be binary radical inverse. Summing inversion contributions over zero bits j in B=2q gives each contribution floor(B/2^(j+2))+b_(j+1). Replacing floors by their real counterparts makes O(log(q+2)) error. Because b_0=0,

    Q(2q)= q(1-eta(q)/2)+O(log(q+2)),
    H(p,q)=q[2l_p+2h_p-h_p eta(q)]+O(p log(q+2)).

Define d_p= integral_1^2 dt/(2l_p+t h_p) = log((2l_p+2h_p)/(2l_p+h_p))/h_p.
For fixed p this is the peer density. The following uniform version is useful:

    #{q>=2 : H(p,q)<=X}
       = X d_p + O(sqrt(X/p)+log(2+X/p)+1),     p<=X.

Indeed q<=X/(5p). Let Y=X/p and M=2^k comparable to sqrt(max(Y,1)). On each of the M residue classes q mod M, eta(q) is confined to a uniquely named cell of width 1/M. Replacing it by the lower endpoint changes q's threshold by at most O(Y/M); the inversion approximation shifts it by O(log(2+Y)). The arithmetic progression count changes by O((Y/M+log(2+Y))/M+1) for each residue. Summation and the Lipschitz Riemann sum prove the stated bound, with uniform constants because h_p/p,l_p/p are bounded above and below. No statistical assumption on high bits is used.

## 2. Two unrestricted strong shores: exact leading witness growth

Use a hyperbola split at p or q <=sqrt X, valid since H>=5pq. The overlap of both p,q<=sqrt X contains at most X pairs. Summing the uniform error above over p<=sqrt X is O(X^(3/4)+sqrt(X)log X). Also

    d_p = f(eta(p))/p + O(log(p+2)/p^2),
    f(t)=log((8-2t)/(6-t))/(2-t).
    
For any dyadically aligned block of 2^k consecutive p, the low k bits permute all grid cells of eta, and each eta(p) lies within the cell. A Lipschitz f therefore differs from its integral by only O(1) in the block sum. Decompose arbitrary prefixes into O(log Y) dyadic blocks, then partial summation yields

    sum_(2<=p<=Y) d_p = c log Y + O(1),
    c = integral_0^1 f(t) dt
      = integral_1^2 integral_1^2 du dv/(4+uv)
      = 0.161538917263... .

It follows that the total **ordered witnesses**, not distinct values, satisfy

    #{p,q>=2 : H(p,q)<=X} = c X log X + O(X).

Unordered witnesses have leading coefficient c/2 since diagonal witnesses are O(sqrt X). Thus unrestricted partners give enough witnesses in cardinality terms, while any capped count family still needs to control collisions. In particular, the average number of ordered witnesses per odd integer <=X (counting unattained integers as multiplicity zero) is 2c log X+O(1). There is no density conclusion for distinct odd integers from this.

## 3. Even ALL compiler-generated partners fail to cover the odds

Let F be every positive binary integer with no adjacent ones, not just a fixed partner. Its exact register recurrence is (p,u)=(1,0) and A:(2p,u), B:(4p+1,u-p), all uniquely. Thus h_p=1+2(p+u), u>=-p/3 (by induction) and l_p=2p+1, so h_p>=4p/3+1. Pair such a partner with an arbitrary unrestricted other strong shore. H>=(16/3)pq.

For a finite cutoff P, the union of all partner p<P has upper natural density <=sum_(p in F,p<P)d_p by Section 1 (witness count, not distinct values). The infinite tail p>=P cannot necessarily be interchanged with a density limit without a uniform estimate, but the product lower bound gives

    # tail witnesses at height <=X <= (3X/16) sum_(p in F,p>=P) 1/p.

There are F_k binary integers of length k with no adjacent ones (F_1=F_2=1 are Fibonacci numbers). At P=2^m,

    sum_(p in F,p>=2^m)1/p
      <= sum_(j>=0) F_(m+1+j)/2^(m+j)
      = (4F_(m+1)+2F_m)/2^m.

Hence the all-partner witness density limit exists and equals sum_(p in F)d_p: fixed finite subsets converge, uniform convergent reciprocal tail controls the rest. Most importantly, it is strictly below 1/2 even if we include the algebraic extra p=1.

Here is an exact rational upper certificate, not a floating-log estimate. At m=20 enumerate the 17,710 no-adjacent addresses below 2^20 via A,B. Bound each integral d_p by composite trapezoidal rule with eight equal subintervals, valid because t->1/(2l_p+t h_p) is convex. Round each positive rational contribution upward to 10^-12. Scaling by 10^12, the sum over p<2^20 is 470563926066; omitting p=1 reduces it to 374648809055. The tail bound above scaled and rounded upwards is 10248541832. Therefore

    upper density (all F partners including p=1) <= 0.480812467898,
    upper density (actual strong F partners p>=2) <= 0.384897350887.

As H is odd, the coverage fractions among odd integers are at most 96.1624935796% and 76.9794701774% respectively. This leaves a positive-density complement even allowing *every* compiler-generated partner and *all* unrestricted variable shores. It is far stronger than bounding the fixed 110 compiler. It still leaves other strong partners, other tournament constructions and collisions open.

For perspective if BOTH shores are compiler-generated, address growth exponent theta=log_2 phi<1 and H>=5pq give O(X^theta log X) ordered witnesses by summing over dyadic p scales, hence zero density. This is incompatible with exact all-odd coverage regardless of the all-modulus CRT success.

## 4. Exact upper certificate replay

```python
scale=10**12
m=20;P=1<<m
def up(a,b):return (a+b-1)//b
st=[(1,0)];S=S2=num=0
while st:
    p,u=st.pop()
    if p>=P:continue
    h=1+2*(p+u);l=1+2*p
    v=sum(up(scale*(1 if j in (0,8) else 2),
             2*(8*(2*l+h)+j*h)) for j in range(9))
    S+=v
    if p>=2:S2+=v
    num+=1
    st.extend([(2*p,u),(4*p+1,u-p)])
F=[0,1]
for i in range(2,m+2):F.append(F[-1]+F[-2])
T=up(scale*3*(4*F[m+1]+2*F[m]),16*P)
assert (num,S,S2,T)==(17710,470563926066,374648809055,10248541832)
assert S+T==480812467898<scale//2
```

The integer certificate was independently computed with BigInt arithmetic. The integral constant in Section 2 is for orientation only and was numerically approximated by a midpoint sum, not used in the rational obstruction.

## 5. Archive dictionary and next question

- [July figurate reciprocal ladder and the harmonic edge](https://github.com/eliottcassidy2000/math/commit/03002749c556a00063137c8e81439723694b96f6): summable reciprocal subfamilies allow a countable union bound, while the unrestricted harmonic edge generates X log X witnesses.
- [July S127 hyperbola off-diagonal energy wiring](https://github.com/eliottcassidy2000/math/commit/063969f455c2cd9590082a4ea593ab7fb7e475bb): distinguish counting physical cells from the target marginal. Here hyperbola decomposition counts pairs, not distinct Hamilton totals.
- [November clone binary radical-inverse height selector](https://github.com/eliottcassidy2000/math/commit/092ac5f5b54755eae580594a26e724ad8f094d98): retain the actual low-bit address and integrate its height coefficient, now uniformly in both physical shore sizes.

The compiler's CRT theorem and the spectrum obstruction are compatible: covering every finite modulus does not fill the integer range. The next real proof direction is to introduce genuinely different partner families with a proven additional density, then explicitly address overlap and exact count padding. A sparse family whose reciprocal measure is bounded below the required budget cannot suffice.
