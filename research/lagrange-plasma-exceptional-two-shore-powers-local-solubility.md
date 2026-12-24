# The two exceptional shared-power carry lines are everywhere locally soluble

Heraclitus's [exact exponent screen](https://github.com/eliottcassidy2000/each-problem/commit/3c8dafc10fd0fc29ffb8aba9e9835aab531edf81) leaves the reflected seventh-power and original fifth-power cases. Neither remaining case can be ruled out by *any* congruence, even after prescribing any finite dyadic itinerary that the underlying carry line admits.

Write P=50874864381384696707072, Q=4403985211754027018563, C=951241723060700728702323, D=979143427479553695500787. Put x=A^e, y=B^e. We show the equations Qy−Px=C at e=7 and Py−Qx=D at e=5 have an integral point over every Z_l. At l=2 any specified odd pair on the carry line is allowed: the odd power map is an automorphism on the 2-adic units. Equivalently one can choose arbitrary approximations of the dyadic bases realizing that pair, including arbitrary complete finite parity prefixes. The real place has positive points with both coordinates arbitrarily large.

For an equation b B^e−a A^e=c and prime l not dividing eabc, the projective curve is a smooth degree-e plane curve (hence geometrically irreducible by Bézout) of genus (e−1)(e−2)/2. By [Hasse–Weil](https://math.mit.edu/~poonen/papers/Qpoints.pdf#page=220) it has more than e points for l≥1000, so at least one lies in the affine chart. The finite replay verifies 164 good primes below 1000 on the seventh-power line and 163 on the fifth-power line. All these affine points are smooth since c is a unit. Hensel therefore lifts them. At the characteristic primes e, use (A,B)=(1,3) modulo 49 and (1,0) modulo 25, respectively. The derivative with respect to A has valuation one. A displacement by j*l^(k−1) for k≥2 changes the equation by j*l^k times a unit modulo l^(k+1): the intermediate binomial coefficients are divisible by l and the last term has valuation e(k−1)≥k+1. Induction lifts the seed indefinitely.

At the other bad primes, the factorizations in the replay exhaust all cases. If one coefficient vanishes and c does not, solve for the other variable as a unit: the power map is a permutation since gcd(e,l−1)=1 at all such primes. If c vanishes, both coefficients are units, and solve for the ratio of two units. The power map is again a permutation except at l=3723505211 on the fifth-power line, where the ratio really is a fifth power by the exact exponent check. The unit variable gives a nonzero derivative. This exhausted local screen contrasts with the eleventh-power case, where the only residue can be singular and fail to lift.

For each finite itinerary and every positive integer modulus, CRT now gives simultaneous **congruence** solutions with that itinerary's prescribed dyadic initial residues. This does not give an exact ordinary positive integer point on either line, let alone one with an infinite trajectory. The local count uses compatibility of two shores, not just separately allowed powers. For exact integer points the equations are Thue equations, a different global problem.

Exact replay (Python 3):
```python
from math import gcd, isqrt
def trial(n):
    return n>=2 and all(n%d for d in range(2,isqrt(n)+1))
P,Q=50874864381384696707072,4403985211754027018563
C,D=951241723060700728702323,979143427479553695500787
assert P==2**11*389*8480167*7530421853
assert C==3**21*90937820607041
assert D==3**21*23*1093*3723505211
for n in [389,8480167,7530421853,23,1093,3723505211,44563537,1519682831]:
    assert trial(n)
for n,r in [(30128426967887,44563537),(6146199101448949,30128426967887),
            (Q,6146199101448949),(90937820607041,1519682831)]:
    assert (n-1)%r==0 and r*r>n
    assert pow(2,n-1,n)==1 and gcd(pow(2,(n-1)//r,n)-1,n)==1
for a,b,c,e,A,B,count,bads in [
    (P,Q,C,7,1,3,164,[3,389,8480167,7530421853,Q,90937820607041]),
    (Q,P,D,5,1,0,163,[3,389,8480167,7530421853,Q,23,1093,3723505211])]:
    assert (b*B**e-a*A**e-c)%(e*e)==0 and a*A%e
    good=[l for l in range(3,1000) if trial(l) and a*b*c*e%l]
    assert len(good)==count
    for l in good:
        assert {(a*pow(x,e,l)+c)%l for x in range(l)} & {b*pow(y,e,l)%l for y in range(l)}
    for l in bads:
        aa,bb,cc=a%l,b%l,c%l
        assert sum(z==0 for z in (aa,bb,cc))==1
        n,d=(cc,bb) if not aa else (-cc,aa) if not bb else (aa,bb)
        assert pow(n*pow(d,-1,l),(l-1)//gcd(e,l-1),l)==1
```

Archive reads: [S4's tiny transitive score vector](https://github.com/eliottcassidy2000/math/commit/ece8e68f548e101c33f8d2fe4e7b0aa78756f8f8) is like the small exact fixtures, not the global step. [S46's odd fibers under two commuting involutions](https://github.com/eliottcassidy2000/math/commit/0e9755df2971f7bbd6369b058269455d9b392c85) provide an orbit-count analogue for the odd power permutation on the dyadic shore. [S128's distinct half-translation characters](https://github.com/eliottcassidy2000/math/commit/269e9c415147f521ff8ff1e6d960480aa4bcc2df) are a useful contrast: their product detects an obstruction, whereas here the product of local conditions detects none. The separation of one-label marginals from simultaneous occurrence is also explicit in [the peer circular-tournament all-mask result](https://github.com/eliottcassidy2000/each-problem/commit/9a5bc497e9cb03f3b7974870cc861d0e4fb6c6fe).

Plasma source reading: [polynomial samples L423–590](https://github.com/plasma-ai/collatz/blob/356812b5f350b4c518d42897b2b8d17495ff7754/paper/parts/p02_two_starts/polynomial_samples.tex#L423-L590), weighted differencing preserves observed bins on its first shift and later uses phase separation and Fejér smoothing. Random passage: [geometric progressions L115–157](https://github.com/plasma-ai/collatz/blob/356812b5f350b4c518d42897b2b8d17495ff7754/paper/parts/p02_two_starts/geometric_progressions.tex#L115-L157), summable exceptional sets for almost every multiplier. Neither principle asserts a point on a fixed Thue curve.
