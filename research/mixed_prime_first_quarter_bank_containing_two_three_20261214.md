# The first quarter for every bank containing sheets 2 and 3

**Exact (finite certificate with uniform reduction).** Let a sheet bank contain 2 and 3 and at least one other sheet. If r is its third-smallest prime, the first normalized cost with denominator four is r+25/4. Below this all costs are half-integers. At equality there is one footprint up to sign, also if the bank includes additional primes close to r. This extends the independently exhausted [r=5 case](https://github.com/eliottcassidy2000/math/blob/b17427515680069a3e2a6fdb6ab1a8da99c519d4/research/mixed_prime_235_exact_first_quarter_20261214.md), not just the general [full-denominator construction](https://github.com/eliottcassidy2000/math/blob/f64b1807e3ca487392c994149941aea87d5171a9/research/mixed_prime_full_dyadic_denominator_every_dimension_20261214.md).

## The stable third direction

Use the [complementary-box bound](https://github.com/eliottcassidy2000/math/blob/b595cd4db5513aca3336e0e88815189c97a090fe/research/mixed_prime_first_fraction_two_smallest_sheets_20261214.md): in a b-block, the normalized cost is at least b|w| for any retained cell w. Put K=r+25/4. A block not using a high level in a prime ≥r has half-integral degree. A block that does must be b=1: any other prime-free index is at least 5, giving cost at least 5r>K. Strip binary factors and take its largest high prime u≥r.

If u≥7, then K≤u+25/4<2u. Only exponent 2 can be high in the u-axis, and no cell there can be high on another axis: that would cost at least 2u. By the zero-line conditions its last slice is ±uB, where B is the unit checkerboard in the other directions. Fix its sign. Write A for the first slice. Just the u-prefix bill is u+2^(-(s−1))||A||₁, where s is the number of retained axes. If u=r, all other high primes are 2 or 3. If u>r then u≥r+2 and the remaining budget on A is ≤17/4. The box bound on A rules out any high prime ≥5 on A. The middle slice is forced, so in either case every axis other than 2,3,u is a binary factor. The three surviving slices are A,−A−uB,uB, with ||A||₁≤25; because the array sums to zero its absolute mass is even and thus ≤24. Choose B with top-left entry −1.

For a 2D zero-line array A, the signed sum on **any rectangle** has magnitude ≤||A||₁/4: split each of the two axes into the given set and its complement and use the four opposite sums. In particular all A-prefixes, and all individual A entries, have magnitude ≤6. At the four B sites, in each candidate axis norm for the middle slice exactly one of the incoming and outgoing terms contains ±u, while the other is independent of u. The bounded A-prefix cannot change the sign of that term for u≥7. At sites outside B there is no u-bearing prefix anywhere, as the two opposite B entries on a line are consecutive. The first slice is independent of u, and the last slice contributes exactly 4u to the unnormalized norm. Thus the full norm is 8u plus a constant depending only on A; the normalized excess over u is the same as at u=7. This also handles banks with extra high primes without a higher-dimensional census.

The finite check below finds exactly one oriented A of excess at most 25/4 giving a quarter (the orientation fixes the sign of B). It has excess 25/4 and first slice

    4  -1  -3
   -2  -1   3
   -2   2   0

Consequently u>r cannot tie. When r=5 and u=5, strip all larger axes and use the linked finite r=5 certificate; the same first slice occurs up to orientation. When r=5 and u>5 the uniform reduction above already excludes a tie. No other nonempty block fits at the first quarter, so these are whole-bank statements.

## Replay at u=7

All A cells satisfy |A_ij|≤6 by the rectangle bound. The 2- and 3-exponents have ranges 0..3 and 0..2, since 8 or 9 would exceed the cell bound. Enumerate the first three rows with their line sums zero; the last row is forced by the column sums.

~~~python
from itertools import product
from collections import Counter
def rows(i):
    d=2**max(i-1,0)
    return [(x,-x-z,z) for x,z in product(range(-6,7),repeat=2)
            if x%d == 0 and z%(3*d) == 0]
def mass(A):
    return sum(abs(x) for R in A for x in R)
u=7
N=0
hits=Counter()
fixture=((4,-1,-3),(-2,-1,3),(-2,2,0),(0,0,0))
for A in product(*(rows(i) for i in range(3))):
    R=tuple(-sum(c) for c in zip(*A))
    if R[0]%4 or R[1]%4 or R[2]%12: continue
    A=A+(R,)
    if mass(A)>24: continue
    N+=1
    T={}
    for i,j in product(range(4),range(3)):
        b=(-1)**(1+i+j) if i<2 and j<2 else 0
        T[i,j,0]=A[i][j]
        T[i,j,1]=-A[i][j]-u*b
        T[i,j,2]=u*b
    S=0
    for e,w in T.items():
        V=[]
        for d in range(3):
            a=sum(T[e[:d]+(v,)+e[d+1:]] for v in range(e[d]))
            V.append(abs(a)+abs(a+w))
        S+=max(V)
    excess= S-8*u
    if S%4==2 and excess<=50:
        hits[excess]+=1
        assert A==fixture
assert N==267 and hits=={50:1}
~~~

The result prices a prescribed multiaxis collision model; it does not imply a graph construction for Erdős #600.
