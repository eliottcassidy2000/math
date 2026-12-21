# Most of the residual OO child still has a linear-height certificate

At the first positive coefficient crossing, put y=T^t(n)=n+δ. For surviving seeds δ≥0 and δ<K_o=Cmax/3^o. The [two-coordinate receipt test](./collatz-first-crossing-dyadic-ternary-combined-receipt-bound.md) leaves an OO child in the forward coordinate. Here is a prefix-free extension for that child and a sharper height bound for the inverse rail.

Use O(x)=(3x+1)/2 and E(x)=x/2. Four new forward words have exact endpoint maps
```
OOEE    (9y+5)/16
OOEOE   (27y+23)/32
OOEOOEE (81y+101)/128
OOOEEE  (27y+19)/64
```
The exact thresholds on n in order are (9δ+5)/7, (27δ+23)/5, (81δ+101)/47, and (27δ+19)/37. In particular **n>8K_o+5** ensures descent on all four classes, and in fact the original n>8K_o+1 also suffices on the second word when K_o≥18/13. For small K_o use the displayed exact inequality, so no averaging assumption is needed.

The four words are prefix-free. Conditional on OO their respective binary weights are 1/4,1/8,1/32,1/16, totaling **15/32**. Together with immediate E and OE this covers **111/128** of all seven-bit subcylinders of each first-crossing class, before using any reverse menu. The statement is a deterministic count over the marked dyadic lifts, not a probability for any particular orbit.

The original inverse multiplier 8/9 came from the legal receipt inverse-even, inverse-odd, inverse-odd. It can be sharper to retain its exact affine offset: at y≡4 (mod 9) it gives z=(8y−5)/9, so the sufficient threshold is n>8δ−5, rather than n>8δ. This illustrates why not to discard the additive receipt when joining either rail.

No iteration claim is made for the remaining classes. The formulae are exact for a given finite continuation; they do not force a word to occur.
