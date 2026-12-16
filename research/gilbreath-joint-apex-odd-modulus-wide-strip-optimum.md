# Odd modulus: wide Pascal strips have just two balanced prefix classes

This complements the [binary every-width pooling law](https://github.com/eliottcassidy2000/math/blob/d08967c3930c93bc40c44dd971a0b4e528335de4/research/gilbreath-joint-apex-exact-dyadic-period-pooling-law.md). Work in the independent-register model for k adjacent bulk apices, with the seed contribution known and overlap interval sums read modulo M. Choose any odd prime p dividing M. For charge exponent n≥2 let P be a power of p with P≥n−1. Then **for k≥P the exact query cost is n+k−2**, even adaptively. The two optimal components are the even and odd prefix sites. This does not say prime overlaps are independent or provide a wall bound.

## A component's indicator satisfies an alternating recurrence

Before taking parity, the n-th prefix charge polynomial is

    (1−X)(1+X)^(n−1),

up to an overall sign. Indeed the discrete derivative adds the 1−X factor to the (n−1)-st Pascal weights. It is necessary to recover the overlap contribution modulo p, where its factor of two is a unit. As in the binary case, on the all-zero adaptive transcript each component must have zero charge in each target, since an offset on one component leaves every queried interval sum unchanged. For general M the offset can be chosen to be M/p, making any nonzero balance mod p visible mod M even after the factor of two.

Thus a component indicator v∈{0,1}^(n+k) obeys (1−E)(1+E)^(n−1)v=0 mod p on the available k rows, extending uniquely to a full recurrence sequence. The sequence (1+E)^(n−1)v is constant. Since 2 is invertible, write v=c+u with constant c and (1+E)^(n−1)u=0. Because (1+E)^P=1+E^P in characteristic p, this implies

    v_(i+P) = 2c−v_i.

A proper nonempty component has both 0 and 1 among its first n sites: if those n were constant, the recurrence would make it constant throughout. Since k≥P, the P-translates of those first n sites also lie in the observed interval and are Boolean. This forces 2c=1 (the two values 2c and 2c−1 must both lie in {0,1}). In particular **every proper nonempty component contains exactly one of sites 0 and P**. There can be at most two such components.

Even and odd sites are in fact separately balanced over the integers: the charge polynomial vanishes at both 1 and −1 for n≥2. Two spanning trees on those sites give n+k−2 intervals and recover the targets modulo M. Thus the lower bound from any single odd factor is already sharp. At n=1 the charge is 1−X, so a constant indicator is required and the cost is k.

## Thick strips

If depth N and width k satisfy k≥the least p-power at least N−1, the full optimum is

    Nk + (N²−3N+2)/2.

At p-power depth N with width N, that is asymptotically 3N²/2, compared with the binary mod-four full-width constant 7/6 at dyadic depth. The comparison is of the same adjacent-apex pooling model at different residue characteristics: an odd factor restricts the balanced classes to the two named parity banks in this range.

The condition k≥P is a sufficient threshold, not a claim of minimal width in each row.
