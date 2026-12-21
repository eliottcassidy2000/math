# A totally ramified dyadic cubic has the same global ladder for a different reason

The [unramified global calculation](https://github.com/eliottcassidy2000/abstract-structures/blob/f06b10b1bb0510410729591d6aca5114dac0c881/abstract-concepts/mumford-crossed-picard-dyadic-and-ternary-norm-ladders.md) leaves a cyclic Picard group of order 2^max(0,e−2) at dyadic thickness e. The same abstract global group occurs in the totally ramified example F=Q(theta), theta³−4theta+2=0, but now an actual rational **sign carry** is needed. Define the order by using the [totally ramified odd-slope local order](./cauchy-hodge-dyadic-relative-units-arbitrary-odd-slope.md) of depth e at 2, and the full normalized crossed order at every odd prime. Then
```
Pic(R_e) ≅ Z/2^max(0,e−2).
```
This is a coefficient-order line-bundle calculation, not a claim that a geometric cycle lattice realizes R_e.

## Two global units fill the dyadic norm-one group

The polynomial is Eisenstein at 2 and has discriminant 148, so its root is a local uniformizer. Put O=Z₂[theta], U_j=1+theta^j O, and N_j=ker Norm ∩ U_j. The units alpha=theta−1 and beta=theta²−3 have global norm 1, by evaluation of the defining polynomial at 1 and at ±sqrt(3). For dyadic valuation normalized by v(theta)=1, the three terms of a coefficient expansion in 1,theta,theta² have distinct valuation classes modulo three.

The two units alpha⁴ and beta/alpha⁶ have exact depths 4 and 5. Indeed
```
alpha⁴−1 = 8−22theta+10theta² ≡ 2theta+2theta² (mod theta⁶),
beta/alpha²−1 = (−4+2theta)/alpha² ≡ 2theta (mod theta⁶).
```
Dividing the second unit by alpha⁴ leaves exact depth 5. Above depth 3 the logarithm applies; the tame different exponent is 2, so Tr(theta^j O)=2^floor((j+2)/3) Z₂. Thus N₄/N₅ and N₅/N₆ each have order two, N₆=N₇, and N₄²=N₇ via log. The two explicit units therefore generate N₄ topologically. Also [N₁:N₄]=4: [U₁:U₄]=8, while the norm is onto the odd rational units from U₁ (rational cubes suffice) and gives 1+4Z₂ from U₄. Alpha has order four modulo N₄ since its first and second powers have depths 1 and 2. Hence alpha and beta generate all of N₁ topologically.

## The rational sign that removes the last dyadic digit

The local twisted ratio takes values in (O/theta^(3e+1))×. Its norm quotient, after the global singleton cubic units fill N₁ and supply the sign −1, is (Z/2^(e+1))×/{±1}. Here the conductor norm follows from Tr(theta^(3e+1) O)=2^(e+1)Z₂. This quotient alone has order 2^(e−1). But the rational full-coordinate sign −1 changes the twisted ratio by 1+theta^(3e), which equals 1+2^e at precision theta^(3e+1). Its norm is 1+2^e mod 2^(e+1). For e≥2 this kills the top order-two digit, leaving the asserted cyclic group; at e=1 the sign quotient was already trivial.

## The odd seams do not retain this sign

The discriminant is 148: 2 is totally ramified and the odd part is 37. Since the defining discriminant has valuation one at 37, that prime is only partially ramified and gives no odd tame seam. There are no other ramified odd primes. At 3 the defining polynomial is irreducible, so the only seam is the order-26 ratio c/b in F₂₇×. On the complementary cubic coordinate, alpha has norm one and has nontrivial residue, thus gives the order-13 part. Independent negation of that coordinate fills the order-two part without changing the dyadic quotient modulo signs. In particular it can neutralize the odd action of the rational full-coordinate sign used above. This yields independence rather than merely counting factors.

Finally F is totally real and the Minkowski bound is at most (2/9) sqrt(148)<3. Its only possible degree-one ideal norm in that range besides 1 is 2; the prime above 2 is principal, since theta has norm −2. Thus the maximal order has trivial Picard group. The conductor-square argument from the unramified calculation finishes the proof.
