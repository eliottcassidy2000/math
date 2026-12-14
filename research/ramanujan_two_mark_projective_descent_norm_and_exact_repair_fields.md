# Two ordered marks make the descent obstruction cyclic

Normalize two ordered points to 0 and ∞, and let the nonempty unmarked bank be S⊂K^×, K=F_(s^e). Write σ(x)=x^s. The [two-mark affine clock](https://github.com/eliottcassidy2000/math/blob/34285aa11fcaf465037119932c5522d3688814b5/research/ramanujan_projective_marked_four_sets_all_field_degrees.md) counts stable classes. Here is a closed criterion for **having a stable chart**, the smallest extension repairing it, and its exact number of charts. It applies to every e and characteristic. Stability and descent remain different tests.

## Exact obstruction and its smallest lift

Assume S is stable up to scaling, choose a with aσ(S)=S, and let H≤K^× be the multiplicative stabilizer of S, of order h. Write N for the norm to F_s, ν=N(a), D=H∩F_s^×, M=N(H). Then ν∈D, since iterating the lift e times gives multiplication by ν on S. All lifts are aH, so the choice-independent obstruction is νM in the cyclic quotient D/M. In particular base descent holds iff ν∈M by multiplicative Hilbert 90.

Put d=ord(νM). In the containing extension F_(s^(er)), all possible lifts still come from aH: a multiplier taking a nonempty set in K^× to another such set is itself in K. Its enlarged norm is the r-th power of its old norm. Thus extension descent holds exactly when r is a multiple of
```
r₀ = d · prod_(l prime, l|d) l^v_l(|M|).
```
Indeed in the l-primary component of the cyclic quotient, if d has positive valuation, the valuation of every representing lift's order is forced to be v_l(d)+v_l(|M|). At primes not dividing d one can choose the lift trivial in that primary component. The choices combine by the Chinese remainder theorem. This distinguishes the order of the obstruction class from the smallest order of an admissible lift: they need not be the same.

The subgroup sizes are
```
|D|=gcd(h,s−1),     |M|=h/gcd(h,(s^e−1)/(s−1)).
```
Every prime in |D/M| divides gcd(s−1,e), because (s^e−1)/(s−1) is congruent to e modulo s−1. In particular when gcd(e,s−1)=1 every stable two-mark class descends.

## Chart counts and the quadratic contrast

For r divisible by r₀, the number of normalized stable representatives cS (marks still 0 and ∞) is
```
(s−1) gcd(r,|M|)/|M|,
```
and their number modulo rational projectivities preserving the ordered marks is |D| gcd(r,|M|)/|M|. Indeed the valid lift multipliers are exactly (h/|M|)gcd(r,|M|) among aH. For each valid multiplier Hilbert 90 gives s−1 choices of scaling c in the enlarged field, and h scalings yield each normalized set. The F_s^×-orbits on the resulting charts have size (s−1)/|D|. For other r both counts are zero. This is the cyclic specialization of keeping the stabilizing lifts in the [projective chart count](https://github.com/eliottcassidy2000/math/blob/b3b8853775a092df6d92b3750a7bbfcc06fb3a8f/research/pgl2_frobenius_all_extension_fixed_powers_cross_ratio_20261214.md), with a closed least-extension formula.

For e=2 and s even, gcd(2,s−1)=1, so **all stable classes with two ordered marks descend**. In particular the [unmarked F₁₆ translated obstruction](https://github.com/eliottcassidy2000/math/blob/3a86186ce559f56d6a2323c78681e3b318c048d0/research/grassmann_F16_frobenius_stable_orbit_nonsplit_descent_20261214.md) cannot remain stable with two ordered marks. For every odd s, there are obstructed two-mark banks already at total size six. Choose a generator g of F_(s²)^× and a=g^((s−1)/2), so Norm(a)=−1. The orbit of 1 under aσ is S={1,a,−1,−a}; its stabilizer is {±1} because the two cosets modulo {±1} are not an order-two subgroup translate (the exponent (s−1)/2 is neither zero nor half the order in that quotient). Hence M is trivial, ν=−1, and r₀=2. Its marked charts first appear over F_(s⁴), at precisely the even extension multipliers, with s−1 normalized representatives in two rational equivalence classes. The first example is the six-point marked bank over F₉; this does not require uniqueness of its *unmarked* projective class.

The calculation separates stabilizer, norm coset, and actual lifts at the marked boundary. It concerns finite chart descent and does not produce a canonical cross-prime Frobenius frame.

**Sharp full list for odd quadratic fields.** Put v=v₂(s−1). The obstruction quotient has order at most two, because H∩F_s^× lies in the norm source and its squares are in M. The possible minimum multipliers are therefore exactly 1,2,…,2^v in powers of two. To attain 2^u for 1≤u≤v, let g generate K^×, set b=(s−1)/2^u, a=g^b and H=⟨N(a)⟩≤F_s^× of order 2^u. Take S=H∪aH, the orbit of 1 under aσ: every two steps multiply by N(a). Its stabilizer is exactly H, because aH has order s+1≥4 in K^×/H and cannot translate the two-element set {H,aH} onto itself. Now M=H² and ν generates H, so d=2 and the formula gives r₀=2^u. On repairing extensions there are s−1 normalized charts in 2^u rational equivalence classes. This is the two-ordered-mark counterpart to the [unmarked odd repair witnesses](https://github.com/eliottcassidy2000/math/blob/b91f77187818926f6139394558a56a9a34026144/research/hardy_projective_descent_exact_repair_degree_F25_20261214.md); the torus calculation gives an exact upper bound as well as all lower witnesses.

## Smallest two-mark bank for every repair degree in arbitrary extensions

Let h be the desired minimum containing-extension multiplier. The attainable h are exactly the divisors of the part of s−1 supported on primes dividing e (including 1). Write e_h for the part of e supported on primes dividing h. **The smallest possible bank has exactly 2+h e_h points, including the ordered marks.** In fact every bank forcing multiplier h has its number of unnamed points divisible by h e_h.

Necessity of the prime support follows from the norm criterion above, and h divides s−1 since it is the minimum order of an element of F_s^× in the norm coset. Pick a lift T=aσ whose norm has exact order h, possible by the minimal-lift calculation. If an unnamed point has T-cycle length j, then
```
T^(j e/gcd(j,e)) = multiplication by N(a)^(j/gcd(j,e)).
```
Thus h divides j/gcd(j,e); at each prime dividing h this requires v_l(j)≥v_l(h)+v_l(e). Every cycle length is a multiple of h e_h.

To attain the bound, work first in the subfield K₀=F_(s^(e_h)). Take a generator g of K₀^×, b=(s−1)/h, a=g^b; its K₀/F_s norm ν has order h. Take S to be the orbit of 1 under aσ in K₀. Every e_h steps multiply by ν, so S consists of e_h cosets of H=⟨ν⟩ and has h e_h sites by the cycle bound. In K₀^×/H the cosets, measured in units of b, have addresses 0,1,1+s,…,1+s+⋯+s^(e_h−2), in the cyclic subgroup of order 1+s+⋯+s^(e_h−1). They lie in an arc strictly shorter than half its circumference. No nontrivial translation subgroup can preserve such a set: the orbit of even one point under the subgroup has equally spaced sites with minimum arc length at least half the ambient circumference. Thus the scaling stabilizer is exactly H; it cannot enlarge in K because it must send 1 to a point of S in K₀. Now H⊂F_s^× and all its primes divide e, so its norm image from K/F_s is H^e. The norm of a from K is ν^(e/e_h), still a generator. The minimum order in that coset is h, as required. For h=1 the single unnamed rational point gives the size-three minimum without using the orbit argument.

For odd quadratic s, this gives 2+2h points and all unnamed sizes divisible by 2h. For instance the sharp minimum forcing a fourfold repair over F₂₅ is **ten points with two ordered marks**, unlike the separate nine-point unmarked obstruction. This is a sharp *marked* cardinality, not a bound on arbitrary projective banks.
