# Span plus first moment: the exact apex pin test

The [known-span pin criterion](https://github.com/eliottcassidy2000/math/blob/77973fc289d3972aea1882971f1c7ba37bf62080/research/gauss-gilbreath-known-span-exact-pin-budget.md) asks what remains after one top moment is saved. The first position moment gives a second exact rule, which depends on the gcd of the gaps between *unpinned labels*, not merely their congruence classes.

On a strict signed sheet let w_i be the marked top coefficients in the apex. Fix all top parities and some exact top coordinates, as well as the exact sum and first moment Σ i x_i. Write q=2^(b−1) for the desired apex modulus 2^b. For unpinned labels U with |U|≥2, choose i₀∈U and put g=gcd{|i−i₀|:i∈U}. The information determines the apex mod 2^b on the whole strict sheet **iff**
```
w_i−w_i0 ≡ λ (i−i₀)/g  (mod q)  for every i∈U
```
for a single λ mod q. With at most one unpinned label the span alone determines it; with two unpinned labels, the two exact moments determine both. Using i rather than the gcd-normalized index in the congruence can give a false obstruction. For example at {0,2,4} and q=2 the vector (0,1,0) fits the normalized indices and does not fit an ordinary affine function of i mod2.

**Proof.** Two lifts differ on U by 2z with Σ z_i=Σ i z_i=0. Eliminate z_i0 by the first equation. The remaining moment map is the primitive form L(z)=Σ ((i−i₀)/g)z_i, so L maps onto Z and there is an integer v with L(v)=1. Every integer vector is the sum of one in ker L and its L-value times v. Thus another coefficient form vanishes mod q on the kernel exactly when it is a scalar multiple of L mod q, which is the stated criterion. Conversely a failing congruence provides an integer variation in that kernel. Scale any positive realization of the strict sheet by a large odd number, then add 2z to the unpinned entries. This keeps all the strict inequalities, exact pins and moments within the pair, and the common parity; the mod-2^b apex differs. Necessity here means uniform determination across admissible data in a strict sheet, not that every individual bounded slice has multiple realizations.

## More exact moments on an interval

If the unpinned labels form a consecutive interval and exact moments through order d are retained, the rule becomes that every forward difference Δ^(d+1)w on the unpinned interval is zero mod q. Indeed replace monomials by the integer-valued binomial basis on those consecutive labels. The first d+1 columns give a triangular determinant-one matrix. The adjacent vectors of alternating binomial weights of order d+1 are in the exact integer moment kernel, and generate it: subtract them successively from the last coordinate inward (the terminal stencil coefficient is a unit), then use the triangular block. The claim follows by testing those local stencils. When fewer than d+2 sites remain the moments already pin the entire interval.

For a nonconsecutive menu and higher moments the general test is the same annihilator test on the exact integer kernel, rather than just a formal polynomial fit mod q. These results concern the information carried by moment readouts; the genuine [two-gap prime alias](https://github.com/eliottcassidy2000/math/blob/88348fbd687c547b76cfe71632f4f9e8fd7eb5fc/research/littlewood-gilbreath-strict-signed-prime-window-two-hole-alias.md) preserves span but changes the first moment, as it must when only two sites move.

## Genuine prime windows that also preserve the first moment

The two strict consecutive-prime lists below have equal half-gap sum 51 and equal zero-based first moment 104. Exactly three entries can move: the difference is the second-difference stencil (−2,4,−2) on sites 1,2,3. The first, fifth, and sixth half-gaps are fixed, as are all parity cells and every strict comparison sign. The half-gap apices are 1 and 3.

```
1898447, 1898467, 1898483, 1898521, 1898527, 1898539, 1898549
3451079, 3451099, 3451111, 3451157, 3451159, 3451171, 3451181

10 8 19 3 6 5        | 10 6 23 1 6 5
2 11 16 3 1          | 4 17 22 5 1
9 5 13 2             | 13 5 17 4
4 8 11               | 8 12 13
4 3                  | 4 1
1                    | 3
```

The common signs are `-+-+-, ++--, -+-, ++, -`. Both inclusive prime intervals were independently checked by trial division. This yields a genuine local alias even with the two moments, but neither window is anchored at 2.

If we insist on anchoring at 2 and drop only the requirement that the last three appends be consecutive, the actual prefix (2,3,5,7,11,13,17) admits prime tails (41,61,107) and (43,59,107). Their gap triples (24,20,46) and (26,16,48) share both moments and the terminal prime. All comparison signs (including the original prefix ties) and parities agree. The successive new edge signs are `+++++++, +-------, +++++-+-+`, and the apices are respectively 3 and 1. These short all-prime tails are not consecutive and do not contradict Gilbreath.
