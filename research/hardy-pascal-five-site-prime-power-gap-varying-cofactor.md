# Five-site carry ties: a growing prime-power factor, not just a prime

In the marked five-site nonreflection problem let q=2h+1, Δ=4h/3−s, and Q=p^r be any prime power dividing odd q. There are absolute constants c,C>0 such that

    Δ+C ≥ c sqrt(Q)/q^(1/4).

Thus Q≥q^(1/2+ε) forces Δ+C ≫ q^(ε/2), even when p is fixed and the complementary factor varies. This complements [Euler’s varying-cofactor prime bound](https://github.com/eliottcassidy2000/math/blob/ff2ebed82712e4e96d78a7dc98cb8486b9a6e3dd/research/euler-pascal-five-site-largest-prime-gap.md), which is sharper for large p, and the [fixed-cofactor prime-power result](https://github.com/eliottcassidy2000/math/blob/dfcbbb0d1091fac038feb1af7ce07d13be023f3a/research/pascal-five-site-prime-power-edge-multiscale-gap.md), which quantizes the scale in powers of a growing p.

Use the uniform upper capacity to replace Δ+C by a quantity comparable with M=1+|Δ|. Suppose along a sequence M=o(sqrt(Q)/q^(1/4)). Then M=o(sqrt(q)). In either endpoint profile the [four marked offsets](https://github.com/eliottcassidy2000/math/blob/47f9066a7c1a7313f27d7f3539f96d2443915f9b/research/pascal-five-site-endpoint-cubic-edge-gap.md) cost M ≫ Q^(1/4), which suffices since Q≤q. Otherwise use the [central quantization](https://github.com/eliottcassidy2000/math/blob/86ddebf6a5e385af86fd842c717fdae30ae457e8/research/pascal-five-site-subroot-central-profile-quantization.md): with c=2 and the named left/right slots oriented there,

    R=q−2d, T=6b−q, H=3T−R∈{14,16,…,28},
    W=18(a+e)−12q=H−8R−36.

The three nonzero marked integers R,T,W are O(M). Set B=gcd(Q,b), D=gcd(Q,d), S=gcd(Q,a+e). They divide T,R,W respectively. Every common divisor of B,D divides H; every common divisor of D,S divides H−36; every common divisor of B,S divides 9H−36, using W=9H−24T−36. These are fixed nonzero integers. As all B,D,S are powers of the same prime, their second and third largest members are absolutely bounded and the largest is O(M). Thus BDS≪M, without throwing out the small primes dividing any of those constants.

The exact trace P ae=2q(ab+de−bd), P=8bd−q(b+d), gives q|abde because q is odd. If x=min(r,v_p(a)) and y=min(r,v_p(e)), then x+y≥r−v_p(BD), and min(x,y)≤v_p(S). Consequently one named odd position z has gcd(Q,z)≥Q/(BDS)≫Q/M. Its normalized coordinate 2z/q has denominator at most O(qM/Q), and odd.

The same central trace estimate gives f_H(2a/q)=O(M²/q) and f_H(4/3−2e/q)=O(M²/q), where f_H(X)=3HX²−(4H+24)X+36. Use 3 f_H(4/3−X) for integral coefficients in the e slot. A nonzero evaluation on the marked rational coordinate is at least a constant times (Q/(qM))². The assumed gap makes the upper error little-o of this, forcing exact vanishing. For H<28 the roots are irrational. For H=28 the allowed limiting roots at the a and e positions are 1/3 and 1 respectively, neither of which can be represented by 2z/q for odd q (an even numerator over an odd denominator). This contradiction proves the bound.

The valuation mechanism is an instance of the [named-slot gluing rule](https://github.com/eliottcassidy2000/abstract-structures/blob/main/cards/kaczynski-observation-gluing-atlas.md): an allocation to the two even slots and an allocation hidden in the odd-slot sum cannot each spend a large number of digits of the *same* prime. It does not rule out many different primes being distributed across different slots, and it says nothing about consecutive-prime gaps or the Gilbreath wall.
