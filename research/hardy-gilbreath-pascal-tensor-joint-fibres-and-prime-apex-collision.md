# The joint Pascal–tensor read can recover all parity and still miss the apex

The [marked tournament matrix seam](https://github.com/eliottcassidy2000/math/blob/14b21c56668a8634c0f75894d3ce9a3d0d0fda2a/05-knowledge/results/hardy_overlapping_tilings_perpendicular_seams_20261212.md) gives coordinatewise products once its matching labels are aligned. In the [relay single-power read](https://github.com/eliottcassidy2000/math/blob/6e8f05b9938d0a6398e0fc43119aa833056bb992/research/hardy-relay-single-power-marginal-versus-joint-window-law.md) those products overlap on one tape. Pair that marked product read with the Pascal row from the [earlier Gilbreath overlapping-window calculation](https://github.com/eliottcassidy2000/math/blob/d51ed8bf08e911d91316cacc6ac11d7224351057/research/hardy-gilbreath-near-dyadic-ragged-gap-pascal-rank.md). The resulting joint fibers are exact. A genuine consecutive-prime collision shows why even a singleton parity fiber does not certify a local integer apex.

## Every depth: a finite register of forbidden initial states

For binary x of length k+m, record the depth-k parity difference row d of length m and the m+1 products y_i of the k consecutive input bits starting at i. The products are an additional marked tensor observer, not a consequence of absolute differences. Parity ignores absolute value, so d=(I+shift)^k x over F₂. The extreme coefficients are 1. Thus the k-bit sliding state q updates by q_(i+1)=A q_i+d_i e, with invertible Pascal companion A and e the last coordinate vector. Each initial state v gives a unique tape for any d.

Write q_i=A^i v+t_i. The product y_i is 1 exactly for the initial state v_i=A^(-i)(1+t_i), where 1 denotes the all-ones vector. A fixes that vector because a constant tape has zero difference. Hence
```
v_(i+1)=v_i+d_i A^(-(i+1))e,    v_0=1.
```
A nonzero product pattern is possible iff its support is a complete equality class of the v_i. It then has exactly one tape. The all-zero product pattern has 2^k−|{v_i}| tapes. With partial product reads, any positive pins the allowed state and all other reads test it; if every reported read is zero, subtract only the distinct queried marks from 2^k.

For dyadic k, A is the cyclic shift: the marks trace a walk toggling one named residue class whenever d_i=1. At every k, e is cyclic for the Pascal companion with characteristic polynomial (z+1)^k. In characteristic two A has order the least power of two ≥k: (A+I)^k=0 and (A+I)^(k−1)≠0, and dyadic powers of A are I plus the same power of A+I. Thus the direction orbit of e has exactly that period; nondyadic directions are not generally single original coordinate flips. A finite exhaustive replay checked 378 (k,d) cases for k≤6 and m≤5.

## Actual primes: preserve parity, mod-eight prime marks, and every comparison sign

Direct trial division verifies that each named block is the full prime list of its interval:
```
63857,63863,63901,63907,63913,63929    half-gaps 3,19,3,3,8
79153,79159,79181,79187,79193,79201    half-gaps 3,11,3,3,4
```
The prime residues modulo 8 agree in order (equivalently here the starts agree modulo 8 and all half-gaps agree modulo 4). The half-gap parity tape is 11110 in both cases. At k=4 the product pattern is (1,0) and d is 1, so this joint read recovers the *entire* parity tape uniquely. The comparison signs, including zeros, agree in every row of the local unsigned triangle. Yet those integer triangles are
```
3 19 3 3 8       3 11 3 3 4
 16 16 0 5        8  8 0 1
  0 16 5           0 8 1
   16 11            8 7
    5                1
```
The raw even apices are therefore 10 and 2. If locally paired with a neighboring 1, these give 9 and 1. Neither block sits at the actual leading prime-2 boundary: this does not refute Gilbreath. It rules out certifying the local magnitude threshold from the named parity tensor, all prime residues mod 8, and all comparison signs, even on genuine consecutive-prime input. The remaining ingredient must constrain the *integer magnitude or the link to the leading wall*, not merely enrich the same binary seam.

## Stronger actual witness: modulo 16 and four exactly known half-gaps

Trial division also verifies these full prime blocks:
```
70979,70981,70991,70997,70999,71011       half-gaps 1,5,3,1,6
216899,216901,216911,216917,216919,216947  half-gaps 1,5,3,1,14
```
The starts agree modulo 16, and the only changed half-gap is the last, by 8. Thus the six named prime marks modulo 16 agree, and the first four integer half-gaps themselves are identical. With variable last half-gap t=6 or 14, the top row is (1,5,3,1,t), then (4,2,2,t−1), then (2,0,t−3), then (2,t−3). All comparison signs agree and the apex is t−5. The binary product pattern is again (1,0); the full binary input is already uniquely decoded. Yet the raw even apex is 2 or 18, with local neighboring-one outputs 1 or 17. Thus even exact knowledge of the four other gaps does not repair this marked residue seam. The missing datum in this example is literally the quotient lost when the last half-gap is reduced modulo 8. These are local consecutive-prime blocks, not the leading prime-2 boundary.
