# Every delayed index-two odd tower attains the unrestricted bound at every height

For p of odd doubling order h=(p−1)/2 with delay s≥2, put V=sum_{u≤t}p^min(u−1,s−1). The [signed construction](https://github.com/eliottcassidy2000/abstract-structures/commit/1f94d7f944b84604cb02783316282ef68fac1b26) gives 2 floor(V/3) ordinary triples. This is already unrestricted-optimal except when V≡2 mod3. The single missing triple can always be supplied: **the unrestricted optimum is floor(2V/3) at every depth**, for either branch of p mod3. Thus at terminal gcd p^t the exact short-hop deficit is ceil(V/3), and preserving negation costs exactly one triple iff V≡2 mod3. This extends the [known 3511-specific extra move](https://github.com/eliottcassidy2000/math/commit/141ed9d5e06f2497db040b51f0468b143cf32770) without assuming that 3 itself has a nonzero phase.

## Some difference of two doubling powers must change the principal phase

Since s≥2, all elements of ±<2> modulo p² are Teichmüller units. There is k with 0<k<h such that B=1−2^k is not Teichmüller modulo p². To see this, set
    F(X)=((1−X)^p−1+X^p)/p mod p = −sum_(j=1)^(p−1) X^j/j.
If 1−T were Teichmüller for every nonidentity T in the order-h doubling group, then F would vanish on every root of X^h−1 over F_p (also at 1). Indeed evaluate at the actual lift T, use T^p=T mod p² and (1−T)^p=1−T mod p², and divide by p. But the coefficient of X in the remainder of F modulo X^h−1 is −1−1/(h+1), nonzero for p>3. Thus a suitable k exists. The sign phase gamma of B in any bank of size M≥p is then a unit modulo M: normalize its residue to 1 using ±<2>, and the coefficient of p cannot vanish mod p.

If the two unresolved sign classes at some level have phases 0 and gamma, retain both ordinary orbits at each. With A=1 in the normalized unit chart, the literal relation
    A + (−2^k A) = BA
uses both signed orbits of phase zero and one orbit of phase gamma. This gives the missing triple.

## Put both reserves in the same bank

If V≡2 occurs via a final stable 2-bank, leave its phases 0 and gamma: use arithmetic progressions in cyclic order of stride gamma to tile all other phases. This is possible since gamma is a unit and M≡2 mod3. The alternating nonstable 1/2 prefix in the p≡2 branch gives only global remainders zero or one, so it produces no omitted case.

Otherwise V≡2 occurs from two final consecutive 1-banks. Put both reserves upstairs by letting one upstairs pair absorb the lower singleton. If M=p, any two distinct upstairs phases can absorb the lower class, so leave four consecutive phases in stride gamma and retain the first two. If M≥p², choose 1≤ell≤3p with ell≡1 mod3 and ell·gamma≡1 modp. In gamma-stride coordinates leave four vacancies
    0, 1, 2, 2+ell.
The two unmarked runs have lengths ell−1 and M−3−ell, multiples of three, and 2+ell<M since p≥7. Keep 0,1 as the two final reserves. The other pair has displacement ell·gamma≡1 modp, hence absorbs lower phase v with 1+pv≡ell·gamma mod M. The lower bank has at least M/p phases, so that v can be selected. Ordinary consecutive triples in a cyclic chart beginning at v+1 leave exactly that lower singleton. This patches every case with the same two physical orbit labels at the end.

No prime with delay at least three is asserted to exist. The argument uses finite congruences and the matching upper bound, not prime-distribution estimates.
