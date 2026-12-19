# Which Wolfram rules descend through Gilbreath parity?

Write S for a spatial shift on binary tapes and D=1+S over F₂. Reducing one Gilbreath absolute-difference row modulo two gives D exactly (equivalently a tilted Rule 90 stencil). In the 256 elementary rules, distinguish a **commuting quotient** D^j F = G D^j, for some rule G on the observed tape, from merely similar pictures. The following is an all-rule classification.

- At depth j=1, exactly 32 rules descend. They induce 16 distinct elementary rules on the derivative tape.
- At every depth j≥2, exactly the 16 affine elementary rules descend.
- Rule 30 does not descend through D^j for **any** positive j, even if one first groups any positive number of Rule 30 time steps into one operation.
- For the affine controls, the center from a single 1 on zero background is eventually periodic with period at most two. In particular Rule 90's center is zero at every positive time, while Rule 150's center is always one.

The last two statements are not a solution to any of the [three Rule 30 prize questions](https://rule30prize.org/). They rule out a proposed exact loss-of-information mechanism and give clean controls for the fixed, single-cell seed. They do not analyze uses of the automaton as a generator or infer a hidden state.

## Classification of the quotient

Two bi-infinite tapes have the same D precisely when they are equal or complementary. If D F respects this quotient, then F(x+1)+F(x) is constant in space for every tape x. Its local function is f(a+1,b+1,c+1)+f(a,b,c). Two disjoint triples can be assigned independently, so this local function must be constant, independent of the triple. Conversely this condition suffices. Each of the four complementary input pairs has one free value, and all four use the same chosen difference δ, yielding 2·2^4=32 rules. In derivative coordinates (u,v,w), one can take the representative (0,u,u+v,u+v+w), so the induced rule is elementary. The only pair of original rules inducing the same output differs by a constant: D of the difference always vanishes, and disjoint input triples force the difference function to be constant.

For j≥2, the kernel of D^j contains the two alternating indicator tapes. If descent holds, for either such tape h the difference F(x+h)+F(x) lies in ker D^j. Choose a power of two Q≥max(j,4). Since D^Q=1+S^Q, this difference tape has period dividing Q. Test any one site and that site shifted by Q. They see the same toggling mask but disjoint triples: the local differences under toggling the center alone, and under toggling both outer inputs, must each be constant. The first forces f(a,b,c)=g(a,c)+βb. In a two-variable Boolean polynomial, a nonzero ac term makes the simultaneous outer toggle have a nonconstant difference a+c+1. Hence g is affine. Conversely, for an affine rule F=L+constant, D^j F=L D^j for j≥1, so all 16 qualify at every depth.

## The fixed Rule 30 witness survives time grouping

Let x be the tape with a single 1, and let x+1 be its complement. They have equal D^j observations for every j≥1. After one Rule 30 step their outputs differ at two sites (the three output ones of x are at −1,0,1; the complement's output has just the one at 1). Both outputs are zero away from these sites because Rule 30 sends 000 and 111 to zero. Rule 30 is left-permutive: toggling the left input always toggles the output. Thus for any two tapes with a finite nonempty difference, their rightmost differing site moves one unit right in the next update. The two outputs therefore remain different at every positive time. Nor can D^j kill their finite difference: if a finite tape is in ker D^j, it is periodic with period dividing some power of two as above, so it must vanish. This proves failure to descend for all time blocks.

## Affine controls at the central column

The affine background follows the single-bit map z↦(a+b+c)z+d, hence is eventually periodic of period at most two. The contribution from the single flipped cell is the constant coefficient of (a X^(−1)+b+c X)^t over F₂. Frobenius factors it into one copy for each set bit of t, with exponents scaled by the distinct powers of two. Any nonzero signed exponent of largest magnitude exceeds the sum of the available smaller magnitudes. Therefore the only counted constant term takes the center term in every factor, equal to b for every t>0. This proves all 16 central periodic controls, including Rules 90 and 150.

## Exact census and replay specification

```
D descendants by original rule number:
0 15 23 24 36 43 51 60 66 77 85 90 102 105 113 126
129 142 150 153 165 170 178 189 195 204 212 219 231 232 240 255

D^j descendants for any j≥2:
0 15 51 60 85 90 102 105 150 153 165 170 195 204 240 255

Distinct induced rules at j=1:
0 18 46 60 72 90 102 116 132 150 170 184 204 222 226 240
```

The enumeration checks the complement difference on all eight triples for each rule. Independently, for depth two it checks D²F on each five-bit input under both alternating toggles, and matches the Boolean-affine list exactly. The named factor and finite-support witness prove the infinite statements, rather than extrapolating from that enumeration.

This complements the archived [all-rule crossing relay census](https://github.com/eliottcassidy2000/math/blob/65c74602c156a836a9091a739f7fb6c902822174/05-knowledge/results/shannon_rule30_crossing_relay_coloring_dictionary_20261211.md): a cheap relay need not be a quotient of the rule. [Local edits versus reads](https://github.com/eliottcassidy2000/abstract-structures/tree/main/concepts/local-update-global-read) keeps the displaced support boundary visible; [clock versus cokernel](https://github.com/eliottcassidy2000/abstract-structures/tree/main/concepts/period-vs-cokernel) separates the periodic kernel from the observed tape; [exact versus noisy traces](https://github.com/eliottcassidy2000/abstract-structures/tree/main/concepts/exact-vs-noisy-traces) separates a shared parity layer from enough information to predict its successor.
