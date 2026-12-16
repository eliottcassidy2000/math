# An exact dyadic menu with any number of balanced seam settings

The [balanced three-port register and Pell switches](https://github.com/eliottcassidy2000/math/blob/d651f6af261222866ec0b895cd51c3de26a3828e/research/mondrian-balanced-port-minimum-area-and-pell-unit-switch.md) fix the driver height and load while two upper ports move in opposite directions. Instead of minimizing one movement, fix a dyadic driver and ask for an entire arbitrarily large integer menu at one common area.

## Exactly e settings at driver drop 2^e

Take e≥2 and h=2^e. For three equal-area tiles of area T, the unchanging driver drop h fixes its width T/h. In increasing order, the upper drops a<b satisfy 1/h=1/a+1/b, or (a−h)(b−h)=h². Thus a=h+u, b=h+h²/u, with 0<u<h and u dividing h². Because h is a power of two, the only choices are
```
a_j = 2^(e-j)(2^j+1),    b_j = 2^e(2^j+1),    j=1,...,e.
```
This lists **all** possible distinct-drop settings, not a selected subset. The least common tile area that makes all of their widths integral, including the driver's width, is
```
T_e = 2^e · lcm(2^j+1 : 1≤j≤e).
```
Indeed b_j is a multiple of a_j and of h. Conversely each b_j must divide T.

At T_e every setting is pairwise noncongruent. The three drops are distinct, so only a swapped-side collision could occur, requiring one of h a_j, h b_j, a_j b_j to equal T_e. For j<e each of these products is strictly more divisible by two than T_e. For j=e, h b_e still fails by its valuation. The two remaining equalities would require the odd lcm to equal either (2^e+1) or its square. Yet it contains both 3 and 5, and 2^e+1 cannot contain both: divisibility by 3 requires odd e, while divisibility by 5 requires e≡2 mod 4. Therefore **T_e is the exact minimum for the full menu at this fixed driver**, and no other ordered distinct-drop settings exist there.

The smaller outgoing height h+a_j has 2-adic valuation e−j, so one named port recovers the exact setting by a dyadic read. The other port moves oppositely and has the same driver load at each setting. For e=2, the minimum T_e=60 gives the two output settings (9,24), (10,16) already seen in the minimum-area census. For e=3, T_e=360 gives (17,80), (18,48), (20,32). For e=4, T_e=12240 gives (33,288), (34,160), (36,96), (40,64).

## Exact area growth

The odd lcm equals the cyclotomic product
```
lcm(2^j+1 : 1≤j≤e) = product_(j=1)^e Φ_(2j)(2).
```
For an odd prime q, let d be the order of 2 modulo q. If d is odd, q never divides a term 2^j+1; it also contributes to no even-index cyclotomic factor, as the next indices supporting q have the form d q^s. For d=2r, q first appears at j=r. The usual valuation identity for 2^k−1 and Möbius inversion of its cyclotomic factors give an initial valuation v_q(2^r+1) at index 2r and one additional unit at indices 2r q^s, s≥1. Equivalently, in 2^j+1 the valuation is zero unless j/r is an odd integer, and is then v_q(2^r+1)+v_q(j/r). The largest value for j≤e is attained at j=r q^floor(log_q(e/r)). This matches the cyclotomic product prime by prime. Neither side is even.

Writing each log Φ_(2j)(2) as φ(2j) log 2 + O(1) follows from the Möbius product because the sum of |log(1−2^(-d))| over positive d converges. And
```
sum_(j≤e) φ(2j)
 = sum_(d≤e, d odd) μ(d) sum_(t≤e/d) t
 = (4/π²)e² + O(e log e).
```
The first equality is φ(2j)=j sum_(d|j,d odd) μ(d)/d. The main term uses the Euler product over odd primes, 8/π², and the error follows by summing O(e/d) and the tail of sum 1/d². Consequently log T_e=(4 log 2/π²)e²+O(e log e). The menu has quadratic bit cost even though its area is large.

This is a complete arithmetic menu with common load, returnable named index, and no internal congruence. It is not a filled rectangular scaffold, a portable fanout, or a SAT reduction.
