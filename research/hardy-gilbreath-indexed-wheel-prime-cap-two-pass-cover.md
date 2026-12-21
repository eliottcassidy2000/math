# Indexed prime cap covers: the small-prime sieve gives an exact two-pass test

[Lagrange's indexed parity credit](https://github.com/eliottcassidy2000/math/blob/fd2071741c7c406141f4c4f35286e979a8360f56/research/lagrange-gilbreath-indexed-parity-credit-cap-witness-cover.md) proved sharp bounds when a gap word may be any positive parity-compatible integer tape. Reintroducing a small necessary condition for primality sharpens that same relaxation. On the million-gap schedule, a wheel through 17 reduces the extra prime witnesses from **100,476 to 60,323** with the same parity and rank premises. No primality rank is certified by merely checking a witness prime.

## Sharp edge test in the wheel relaxation

For two indexed primes with a supplied intervening half-gap parity tape, put h=(p−1)/2. Each next h residue mod 2 is fixed immediately by that tape. A true intervening prime must also avoid the zero class mod every selected odd wheel prime below the left endpoint. This is a position mask: 2h+1 must be coprime to the wheel product. No test of actual primality of the putative interior positions is made. Form the earliest admissible increasing sequence E using a forward pass from the left anchor, and the latest admissible increasing sequence L using a backward pass from the right anchor. Interior positions use exactly the prescribed residues mod 2 and this same wheel. The endpoints are pinned. Detect inconsistent inputs if the forward greedy would reach the right endpoint too early or pass it (equivalently, the constructed chain with fixed endpoints is infeasible).

Every admissible indexed layout lies coordinatewise between E and L. For any particular index i, the **exact maximum half-gap** is L_(i+1)−E_i: take the earliest prefix through i and the latest suffix from i+1. They concatenate since at least one feasible layout exists and E_i is below its (i+1)-st coordinate, which is no larger than L_(i+1). Both halves keep all prescribed residues, so the bound is attained in the relaxation. This tests all caps on a candidate edge in two linear passes, including nonconstant caps. The empty wheel reproduces parity credit.

For choosing which true indexed endpoints to verify, feasibility is hereditary under cutting at another actual indexed prime. Any synthetic layout on the smaller edge can be extended through an enclosing edge using the actual indexed primes outside it, keeping both wheel and parity constraints; an enclosing edge that passed cannot hide a smaller edge that fails. Farthest-feasible greedy is therefore optimal, by the same prefix-dominance argument as for parity credit. With the eight right anchors already verified, insert them for free and minimize in each segment. The result is optimal in this *specified relaxation with forced free anchors*, not a minimum across all prime proofs or a claim that the ranks are free to establish.

## Exact finite census

Independent sieve through 16,290,089 and the same eight segments and caps 36,43,43,57,66,74,77,77 as [the variable-cap chain](https://github.com/eliottcassidy2000/math/blob/de69cae4eed7dd0e59477987c21199fde8a5a3ad/research/gilbreath-aligned-variable-height-cap-prime-witness-cover-million.md):
```
wheel primes             forced segment jumps    extra after 8 free anchors    crossing jumps
none                         100484                    100476                    100479
3                             87733                     87725                     87729
3,5                           81153                     81145                     81148
3,5,7                         74607                     74599                     74605
3,5,7,11                      69678                     69670                     69674
3,5,7,11,13                   64545                     64537                     64541
3,5,7,11,13,17                60331                     60323                     60327
```
The through-17 forced counts are 190,388,958,1,616,3,246,6,681,14,505,32,747. The strongest example by full jump length is **1,748,797 to 1,749,569**, a jump of 772 over 70 half-gap slots. Rank and parity alone permit a half-gap of 288; the wheel two-pass relaxation certifies cap 74, and literal trial division gives actual maximum half-gap 18. The ordered slot parity string, verified by trial division of the entire interval, is
```
0111110010100101110110101001011100100010110111011001111010011111011000
```
These different maxima make the remaining gap between wheel and actual-prime information explicit.

Replay: sieve actual indexed primes and store half coordinates h. For each wheel, tabulate strict predecessor/successor offsets for both mod-2 target residues on one period 2 times the product of the odd wheel primes. Enumerate candidate right endpoints from the current left anchor until infeasibility; update E by the successor offsets and run the latest pass using predecessor offsets from each candidate endpoint. Test L_(i+1)−E_i against the cap at i, commit the previous passing endpoint, and repeat. The first failure stops the scan by heredity. Named endpoint primality still does not prove its correct consecutive-prime rank or the supplied top parity; this result does not remove those independent costs or supply an infinite prime-gap bound.
