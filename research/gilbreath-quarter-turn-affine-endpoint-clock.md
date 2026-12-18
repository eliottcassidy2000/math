# Four equal discriminants give a quarter-turn clock on a live affine tape

There is a positive-drift two-height tape with the depth-six cyclic parity mark, nonempty wheel at every prime, and the following individual bound for actual prescribed prime endpoints. Under Dirichlet GRH its full block count is at most (1/4+o(1)) log² A as its start A grows. The tape is different from the [minimum-height drift-30 half-turn tape](https://github.com/eliottcassidy2000/math/blob/67fca88bf3f1db714e3c29a878d2a39fc3a1d251/research/gilbreath-drift30-half-turn-splitting-clock.md).

## The tape and the four marks

Use the little-endian mask 113, heights (u,v)=(3990,7980), and drift h=7980. The high positions are 0,4,5,6, so the even- and odd-shore high counts are 3 and 1. The sixth Pascal XOR on the length-eight cyclic mask is one everywhere: the surviving coefficients of row six are precisely 0,2,4,6.

For any mask write H_r for its prefix high count and w for its total high count. Put D=v−u>0. Using the same marked endpoint polynomials as the half-turn proof, the discriminant differences simplify to

    (Δ_r−Δ_0)/h = h r(r−8)+2D(wr−8H_r).

At h=2D and mask 113, the normalized shifts (Δ_r−Δ_0)/h² are
    (0,−11,−12,−11,−8,−11,−12,−11).
The four odd phases have identical discriminants. Equal discriminants give exact translations between the corresponding polynomials by (s−r)/8. Thus those odd phases of a single split or ramified discriminant give four copies of a root separated by quarter turns in the modular block-time circle. For every odd p not dividing h the longest space between those four indices is ceil(p/4): the four residues of 0, 1/4, 2/4, 3/4 mod p sort into points with floor(p/4) or ceil(p/4) spacing; this follows by using p≡1 or 3 mod 4. For A>p, any run of ceil(p/4) complete blocks includes an endpoint divisible by p and larger than p. The root may be double; one root suffices.

As in the half-turn proof, [Lamzouri–Li–Soundararajan, Theorem 1.4](https://arxiv.org/abs/1309.3595) supplies a splitting prime at most (1+o(1)) log² A under Dirichlet GRH for one fixed odd phase. Its discriminant is affine decreasing in A, and the quadratic character with modulus including 2h has index two for all large A. Thus the quarter-turn yields the asserted constant. This does not make any assertion about prime endpoints being consecutive.

## The wheel is live at every prime

For p dividing h, p divides both heights since h=7980 and u=3990, so every offset is zero mod p and any nonzero start is admissible. For odd p outside h, the normalized discriminants are a common translate of {0,−8,−11,−12}, and their common shift ranges over every residue as the start varies. It suffices to find a translate of the four shifts into nonzero nonsquares. The only odd primes below 400 for which this fails are 3,5,7,19, exactly the odd divisors of h. For p≥400 the quadratic-character product argument in the [all-prime affine wheel proof](https://github.com/eliottcassidy2000/math/blob/168f4efe315f824f9dd6b1ee0aae8184e0b1172f/research/gilbreath-depth-six-infinite-admissible-affine-drift.md) gives at least p−17√p−32>0 for the expanded, unnormalized surviving mass, even after deduplication. This proves admissibility of every finite prefix, not actual simultaneous primality at a common starting integer.

For comparison, mask 232 is the other parity-marked quarter-turn mask, with odd bad primes 3,5,7,13,23. For an all-wheel tape at h=2D, each bad odd p must divide h, and then must also divide u: otherwise the block offsets at phase zero are 8ut modulo p, which traverse all residues. The heights must be even, so D is even. In particular 7980 is the least positive drift among the all-wheel parity-marked tapes with an equally spaced four-phase fiber, and 3990 is the least positive u for mask 113 at that drift.

## Exhaustive rational fiber check

A fiber is the set of phases having exactly equal integral discriminants, not phases that happen to coincide modulo a selected p. Every isolated positive slope h/D where a new fiber appears is the intersection of two of the eight lines in the simplified difference formula. Away from those slopes only identical lines remain, and there are at most two of those (the quadratic coefficient r(r−8) occurs at most twice). Thus the following enumeration is exhaustive. It verifies that any fiber has at most four phases and any equally spaced four-phase fiber occurs at h/D=2 on the masks 105,113,232,240. Of those only 113 and 232 have the depth-six cyclic parity mark. In particular the quarter constant is the best obtainable from translations of a single root across one integral discriminant fiber for this two-height, eight-phase architecture. This last statement does not rule out a better bound using more than one discriminant or using information about both roots.

~~~python
from math import isqrt
from fractions import Fraction
from collections import defaultdict

def check_wheel(shifts):
    bad = []
    for p in range(3,400,2):
        if any(p%d == 0 for d in range(2,isqrt(p)+1)):
            continue
        squares = {x*x%p for x in range(p)}
        if not any(all((x+s)%p not in squares for s in shifts) for x in range(p)):
            bad.append(p)
    return bad

assert check_wheel([0,-8,-11,-12]) == [3,5,7,19]
assert check_wheel([0,-3,-4,-8]) == [3,5,7,13,23]

quarter = set()
largest = 0
for mask in range(256):
    bits = [(mask>>i)&1 for i in range(8)]
    A = [2*(sum(bits)*r-8*sum(bits[:r])) for r in range(8)]
    B = [r*(r-8) for r in range(8)]
    slopes = {Fraction(A[s]-A[r],B[r]-B[s])
              for r in range(8) for s in range(r+1,8) if B[r]!=B[s]}
    for q in slopes | {Fraction(1,1000)}:
        if q<=0:
            continue
        fibers = defaultdict(list)
        for r in range(8):
            fibers[A[r]+q*B[r]].append(r)
        for F in fibers.values():
            largest = max(largest,len(F))
            if len(F)==4 and all((F[(i+1)%4]-F[i])%8==2 for i in range(4)):
                quarter.add((mask,q,tuple(F)))
assert largest==4
assert quarter=={(m,Fraction(2),(1,3,5,7)) for m in [105,113,232,240]}
~~~

A cyclic-address analogy is the [Bott and Chan–Pak marked continuation](https://github.com/eliottcassidy2000/math/commit/a68f25dff7103f848ff121a44df93837336339bc): one aggregate return still carries four distinct physical addresses. Here that retention yields the explicit prime-endpoint bound; it does not solve Gilbreath's prime-2 wall.
