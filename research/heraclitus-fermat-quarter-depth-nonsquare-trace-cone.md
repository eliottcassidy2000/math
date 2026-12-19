# The Fermat quarter-depth trace cannot be a square in a variable cone

Let DE=2^M+1 with 1<D≤E, r=v₂(D−1)=v₂(E−1), d=M−4r>0, B=2^r, ρ=2^d, and D=1+aB,E=1+bB. Write q=(a+b)/B. The [signed linear descent](https://github.com/eliottcassidy2000/math/blob/134d1ae0cf6f30bc79015545b73640848dbfa566/research/heraclitus-fermat-quarter-depth-signed-linear-descent.md) supplies a bound on B/a, not just on a preselected finite list of q.

**Result.** If **r≥6d+4**, then q is not a perfect square. More generally the sufficient region is r−2d−3≥0 and (r−2d−3)²≥d²+2rd, with r≥4. This covers all q at d=4 for every Fermat rung n≥7 and all q at d=8 for n≥8. It strengthens only the square-trace branch of [the finite joint phase sieve](https://github.com/eliottcassidy2000/math/blob/6739c653bfbf6f44428ab7a87335e518b378254f/research/heraclitus-fermat-quarter-layer-joint-phase-sieve-2500000.md). Nonsquare q remains open.

## The uniform trace cap

The factor relation gives a+b=qB and ab=ρB²−q with q odd. If a≥B then b<ρB, giving q<2ρ, below B/4 in the sufficient region. If a<B, signed descent gives B/a<2^{d(1+√(1+2r/d))}. Then q<1+ρB/a<1+2^{d(2+√(1+2r/d))}≤1+B/8<B/4. The sufficient region is exactly the squared inequality for the last exponent to be ≤r−3, including its sign condition. At r=6d+4 the slack in the squared inequality is 3d²+1, and it increases thereafter.

## The odd square split

Let X=(b−a)/2. It satisfies X²=(q²−4ρ)B²/4+q. The coefficient q²−4ρ is odd; it cannot be negative because B²/4>q and X²≥0. If q=t² is square, X>t, both are odd, and (X−t)(X+t) has valuation 2r−2. One factor has valuation 1 (their sum and difference cannot both be divisible by four), and hence a factor is at least B²/8. But X≤qB/2: the next integer square after (qB/2)² is more than q above it. The trace bound q<B/4 implies X+t≤B²/8−B/2+√(B/4)<B²/8. Contradiction.

This uses the special parity and signed descent of complementary factors of 2^M+1 only. It does not construct a divisor or prove there are exactly five Fermat primes.
