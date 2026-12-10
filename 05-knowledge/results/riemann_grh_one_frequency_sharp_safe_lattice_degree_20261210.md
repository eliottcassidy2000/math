# A single lattice frequency has a sharp safe packet at the shortest possible degree

December 10, 2026. The [conductor-five single-lattice tests](https://github.com/eliottcassidy2000/math/commit/fe4491cec6b0da75b21b7c4460ac794656789027) must keep track of both coefficient positivity and extra roots. In the one-frequency case the two demands can be met at the same minimum lattice span, with at most four nonzero coefficients. The argument also gives an independent safe exact packet for arbitrary collections by multiplication, though it does not optimize their joint width.

Fix a log-lattice step h>0, put w=e^(hz), and fold hω modulo 2π by reflection to θ∈[0,π]. A packet with positive weights at its occupied lattice sites corresponds after translation to a polynomial P with nonnegative coefficients, positive constant and leading coefficients. One asks for P(e^(iθ))=0, with all zeros of P on |w|=1 so that every Mellin zero is on the imaginary axis in the centered coordinate.

If θ=0 this is impossible. Otherwise the minimum degree is

    d = ceil(π/θ).

At θ=π/d the unique normalized minimum is the two-endpoint packet. At a strict phase π/d<θ<π/(d−1), the minimum number of occupied sites at this degree, under the all-unit-roots condition, is three when d is even and four when d is odd.

## Lower bound

For lower degree all occupied phases lie in a strict open semicircle, so no nonnegative weighted sum can vanish. At degree d with θ=π/d the only phases on the separating line are the two endpoints; cancellation forces equal mass there.

Under the all-unit-roots condition a real positive-endpoint polynomial is reciprocal: the reciprocal root set is its conjugate root set, and its two end coefficients are equal by the product of root moduli. Thus support is mirrored through d/2. If d is odd there is no fixed middle site, so any improvement over two endpoints needs at least four occupied sites. If d is even it needs at least three. In the strict phase range the endpoint pair alone is not zero.

## Attaining the minimum

For even d use

    P(w)=1 − 2 cos(d θ/2) w^(d/2) + w^d.

Its middle coefficient is positive in the strict range, and in w^(d/2) it is a quadratic with conjugate unit roots. It cancels the chosen phase and is safe.

For odd d≥3 use

    P(w)=1 + w^d + t(w+w^(d−1)),
    t = −cos(d θ/2)/cos((d−2) θ/2).

Here 0<t<1: the denominator is positive, and the sum of the two cosines is 2 cos((d−1)θ/2)cos(θ/2)>0. Cancellation follows directly. On w=e^(2ix), its centered real value is 2[cos(dx)+t cos((d−2)x)]. At x=jπ/d, j=0,…,d, the sign is (−1)^j because t<1. The successive d intervals between these sample points contain d distinct circle roots; the polynomial has degree d, so these exhaust its roots. The endpoint case d=1 is just 1+w.

As h→0 the width dh tends to π/ω from above, without requiring a real perturbation of the knot positions once the lattice is fixed. If exp(h) is a rational square then all dilation sites are rational squares, though the exact weights above need not be rational. For several frequencies, on any non-aliasing common lattice multiply the respective packets. This gives positive exact readings with no off-line zeros and degree at most the sum of the one-frequency minima. No claim is made that this product uses the shortest multiple-frequency window, or that any prime sign follows from this construction.
