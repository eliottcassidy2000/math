# Cost-one two-chamber relay still has no field section

Let p≥5. Take two zero-cost matrix chambers in a relay network, one of them, A, of height h_A≥2 and size m_A≥2. Suppose the two opposite shortest costs sum to one (both directions are active). The reduction of the full relay group to its field quotient does **not** split. This closes the two-chamber case of the [cost-one question](https://github.com/eliottcassidy2000/math/blob/77777c901fad1b0852dc75434665cf6e17cb0f00/research/littlewood-relay-reductive-shadow-lifting-obstruction.md). The unrestricted case with several chambers is not covered.

Let g be any lift of the field element which is one elementary transvection in A and identity in the other chamber B. Use integral representatives in the block chart of the [full relay group](https://github.com/eliottcassidy2000/math/blob/fe1e4a1e0f1f01e68ba6195f74f2eeea21322637/research/riemann-relay-zero-cost-block-ldu-and-integral-order.md). Write its A-block as U+pE, U=I+N where N is a matrix unit and N²=0, and its B-block as I+pF (if h_B=1 choose F=0). Call the intervening blocks X,Y; their valuations sum to at least one. Reduction at unequal heights is compatible with the ascent cost, so we may calculate the final A-block modulo p² by ordinary block matrix products of lifts.

In the A-block of g^p, a term containing two complete excursions into B is divisible by p². A single complete excursion can ignore all the diagonal corrections pE,pF, since the excursion already costs one. The no-excursion term is
```
(U+pE)^p = U^p + p Σ_(r=0)^(p−1) U^r E U^(p−1−r) mod p².
```
The summed coefficients are polynomials in r of degree at most two, so every sum vanishes mod p at p≥5. It leaves U^p=I+pN.

For the one-excursion terms let r and s be the numbers of A-steps before and after the two intervening edges. There is exactly one number of B-steps for each r,s≥0 with r+s≤p−2, and the contribution is
```
Σ_(r+s≤p−2) (I+rN) XY (I+sN).
```
The four coefficients of XY,NXY,XYN,NXYN are respectively binom(p,2), binom(p,3), binom(p,3), and binom(p,4). For instance the last is the coefficient of t^(p−2) in t²/(1−t)^5, obtained by multiplying the generating functions for r, s, and the number of remaining B-steps. All four are divisible by p. Since XY is already divisible by p, the one-excursion contribution vanishes mod p² even at p=5. Therefore the A-block of g^p is I+pN, not identity. Every lift has order larger than p; a section would have to lift the order-p field element to an order-p element, contradiction.

The argument uses exactly two chambers. With more chambers a single low-cost excursion can include additional edges without spending another p-adic digit, and the four binomial coefficients above no longer count all its contributions.

## Bounded-length generalization

The same nonsplitting holds for any number of chambers as long as every cost-one excursion from A back to A in the shortest-path block graph has at most p−3 off-diagonal hops. In particular it holds if there are at most p−3 chambers. For a fixed excursion with ℓ hops, there are ℓ+1 positions for diagonal steps; distributing the p−ℓ remaining steps across them gives coefficient binom(p,ℓ). Weighting by the number of diagonal steps at the first or last position gives binom(p,ℓ+1), and weighting by their product gives binom(p,ℓ+2): multiply the elementary generating functions, replacing (1−t)^−1 by t(1−t)^−2 at each marked position. These are the same four coefficients multiplying the two endpoint factors I+rN and I+sN. They vanish modulo p whenever 1≤ℓ≤p−3. All intermediate diagonal blocks reduce to identity; internal p corrections still cost too much. The only surviving term is again I+pN.

An excursion of cost one cannot visit another chamber twice. Otherwise a proper subwalk is a nontrivial cycle and costs at least one (zero-cost cycles have been contracted); removing it leaves a nonempty return to A costing at least one more, contradiction. Thus the number of chambers bounds ℓ and gives the claimed sufficient condition. A cost-one excursion of length p−2 is the first place this binomial argument can fail, since its last coefficient becomes binom(p,p−2+2)=1; this is a failure threshold of the proof, not an established splitting example.

## Sharpness of the single-transvection obstruction at p=5

The threshold p−2 is real for individual lifts. At p=5 take A=({Z}/25)^2, B=C={Z}/5, with the two-way zero-cost arrows within A and the external cycle A→B→C→A. In coordinates (A_1,A_2,B,C), set
```
g = I + E_12 + E_31 + E_43 − 5 E_24.
```
Its A-block has determinant one; eliminating that block changes B→C data only by multiples of five on the short coordinates, so its two other block pivots are also one. Its cross-block entries have the prescribed ideals. The block normal form therefore places it in the generated relay group. It reduces to the desired field transvection under the reductive quotient. Rowwise modular multiplication (moduli 25,25,5,5) gives g^5=I: on the A diagonal, the three-edge excursion contributes −5N from the single coefficient binom(5,5)=1, canceling +5N. All remaining entries of g^5 vanish off the identity by the binomial expansion; the same identity is verified directly by multiplying the displayed 4×4 matrix five times.

Thus two chambers forbid even one order-p lift, whereas three chambers suffice at p=5 to permit such a lift. This does **not** give a section of SL₂(F₅): it realizes one order-five element upstairs, not all the field relations.
