# Ternary Gilbreath pin closure is not matroidal, and a far apex can need every pin

The [exact ternary Horn-closure theorem](https://github.com/eliottcassidy2000/math/blob/cf5f924d9e49dd183e1de3bd0ffa8acee7a08a8e/research/weil_gilbreath_ternary_joint_zero_pin_horn_closure_20261215.md) allows a direct test of what kind of discrete geometry this is. **Exchange fails** even after fixing a realizable first-fold mask. The usual Pascal shadow fails to predict that exchange, and there is no bounded-size explanation just in terms of same-row pins. This is a statement about the sign-relaxed ternary model, with an actual prime witness for the failure of the linear shadow.

## Six primes, same residue word and opposite outcomes

Take n=6 prime sites with unit residue word 211211 mod 3. Its first fold has four nonzero cells. In the next row name the three cells L,Y,R, and let X be the apex two folds later. Start with zero pins Z={L,R}.

- X is not forced by Z: keep Y nonzero, and in the intermediate row assign opposite representatives to the two resulting nonzeros. The apex is nonzero.
- X is forced by Z∪{Y}: the whole three-cell row is then zero.
- Y is *not* forced by Z∪{X}: keep Y nonzero, and instead assign equal representatives to both intermediate units. Their difference is zero.

Every displayed consistent branch is permitted by the disjoint-path sign argument of the Horn theorem. Hence X∈cl(Z∪{Y})\cl(Z) but Y∉cl(Z∪{X}), contrary to matroid exchange. This also gives the smallest abstract triangular counterexample on the three-cell row, even though at the original gap level one must respect which residue words can occur.

The consecutive-prime block (7211,7213,7219,7229,7237,7243) has that residue word and literal half-gap tape (1,3,5,4,3). Its next rows are (2,2,1,1), (0,1,0), (1,1), (0). Thus X=0 and Y=1 already occur on actual primes. But at the **same residue word** the consecutive block (6203,6211,6217,6221,6229,6247) gives half-gaps (4,3,2,4,9), then (1,1,2,5), (0,1,3), (1,2), (1). It has the same pins L=R=0 mod 3 and X=1. The Boolean Pascal linearization over F₂ of supports would read the two-step apex as L⊕R and force X=0, so it does not provide a ternary support implication. A third consecutive block (64919,64921,64927,64937,64951,64969), same residue word, has half-gaps (1,3,5,7,9) and realizes the all-zero row. All three branches occur in the sieve through 100,000, not just on synthetic sign chambers.

## Arbitrarily large minimal same-row explanation

Use a first-fold row of m+1 nonzero cells, obtained from the periodic unit residue word 211 (no constant triple), and use its child row of m cells as the marked row. **Every** zero mask on the marked row is attainable: the required equalities and inequalities on adjacent first-fold units are path constraints. From that row onward the maximal support evolution is OR, so one nonzero anywhere in the marked row can reach the apex. Therefore all m zero pins are necessary to force the apex zero in the projected top-to-apex relation. All m are also sufficient by direct folding. This gives minimal explanations of unbounded size even though individual Horn clauses have size three.

There is also an exchange-failure family: pin every marked cell except one interior Y to zero. OR sends Y to both cells in the penultimate row. Opposite representatives make the apex nonzero; equal representatives make it zero without Y going zero. Adding the Y pin instead forces the apex zero. This holds at arbitrary m≥3.

The [ternary closure concept](https://github.com/eliottcassidy2000/abstract-structures/commit/45f4efab7e21df0e959e0a4db9e267fc65db8c85) is thus a local Horn geometry, neither an exchange geometry nor the [one-sided Pascal phase read](https://github.com/eliottcassidy2000/math/blob/e4309672483ed3e8cf4aafb9856c9d6f0d3debbc/research/rule90-right-boundary-exact-dyadic-addresses.md). Neither the sign freedom nor the unbounded explanation gives a distribution or a proof of the wall starting at 2.
