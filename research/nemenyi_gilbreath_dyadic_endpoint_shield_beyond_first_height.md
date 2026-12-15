# The full dyadic pure-interior shield, including endpoints above the pulse height

A cone spans distance 2^m, m≥2. Its two endpoints are arbitrary nonnegative real heights w,v; all interior heights lie in {0,h}, h>0. Then **every** such interior gives apex |w−v| exactly in the following closed regions (endpoints may be exchanged):

1. Both endpoints are in [0,h].
2. Both endpoints are in [h,2h].
3. One endpoint is exactly 2h and the other is in [2h,3h].

There are no other cases. If the condition fails, an interior with just one pulse immediately next to an endpoint already witnesses failure in at least one of the two orientations. This generalizes the [capped-endpoint shield](https://github.com/eliottcassidy2000/math/blob/86afb34827d25247301f5e53b8c0d723f71fc421/research/gilbreath_pure_interior_endpoint_shield_exact_parity_coordinate_price_20261215.md). It says nothing about a mixed interior; equal residues do not imply purity.

## Why two boundary tests suffice

Scale h to 1. Set N=2^m−1 and F(x)=|x−1|. The [two boundary clocks](https://github.com/eliottcassidy2000/math/blob/62da31dafd615c5702e562d2158dd6e65ad6e565/research/gilbreath-three-pulse-two-endpoint-clock-rule90.md) give apex |F^L(w)−F^R(v)|. An empty interior has L=R=0; otherwise both counts are positive, since both Pascal trace matrices are invertible. They have the same parity at this span. A single pulse next to the left or right boundary gives (N,1) or (1,N).

For sufficiency in region 1, a common reflection preserves distance. In region 2, both endpoints first pay one subtraction and enter region 1, regardless of the positive counts. In region 3, after that first subtraction the pair is (a,1) with 1≤a≤2. If both remaining counts are odd the pair becomes (a−1,0). If both are even and the first count is nonzero the first value becomes 2−a and the second stays 1; if the first is zero it stays a. All cases give distance a−1.

For necessity take w≥v. If w>1>v, use (L,R)=(1,N). The tested equality |w−2+v|=w−v would force w=1 or v=1, a contradiction. If both are at least 1 put a=w−1≥b=v−1 and g=F^(N−1). This map fixes [0,1], strictly decreases any x>1, and on [1,2] equals 2−x. If a≤1 we are in region 2. If b>1, then |a−g(b)|>a−b, failing one boundary test. In the remaining case a>1≥b, the other test requires g(a)=2b−a, so a≤2b≤2; substitution of g(a)=2−a forces b=1. This is exactly region 3. At distance two (excluded above) both ends pay the same one fold; the larger-interval classification is not asserted there.

## The two clock counts are a punctured Boolean zeta transform

This also explains what the common parity forgets. For a binary interior of arbitrary length N, index each boundary's trace by t=0,...,N−1, and write its individual bits as l_t,r_t. The left representation of the right unit vector at j is

    l_t = binom(N−1−t,j−t) mod 2   (t≤j; zero otherwise).

Indeed inverse Pascal gives the reversed seed at i as binom(N−1−i,j) modulo 2. Its t-th left endpoint read is the coefficient of x^j in the sum of binom(t,i)(1+x)^(N−1−i). In characteristic two that sum is x^t(1+x)^(N−1−t). Reverse the clock addresses (b=N−1−t, a=N−1−j); the map is then l(b)=XOR of r(a) over submasks a of b. For N=2^m−1 this is evaluation of a Boolean multilinear polynomial at all subsets except the full set; its named monomials are the right clock sites. Each monomial has odd weight on that punctured domain, explaining parity equality without asserting equality of payment totals.

If the right clock pays exactly once at address a, the left clock pays 2^(m−popcount(a))−1. Thus its possible counts are 1,3,...,2^m−1, where the list consists of one less than powers of two. If the right clock pays twice, at a and c, the left count is
    2^(m−popcount(a)) + 2^(m−popcount(c)) − 2^(m−popcount(a|c)+1).
The union mark matters, not merely the two individual popcounts. More generally the integer XOR inclusion–exclusion formula uses every union of a nonempty selection of active right addresses. For a nonzero degree-d clock polynomial the full-cube weight is at least 2^(m−d): split off one variable of a degree-d monomial and induct on its nonzero difference polynomial; each nonzero difference forces a 1 in at least one of the two halves. Puncturing removes exactly the right payment parity viewed as an ordinary bit. The sharp cases are a single degree-d monomial, and (when 1≤d≤m−1) a degree-(d−1) monomial times 1+x_i on a new coordinate. This gives the weight bound directly, with no probabilistic approximation.

Exhaustive replay on all binary interiors at spans 2,4,8,16 confirms the one- and two-payment spectra. The full shield was replayed at spans 4,8,16 on 4,590 endpoint/height triples with h=1,...,5 and 0≤w,v≤5h. These are pure-collar models, not evidence that an actual prime collar is pure.
