# The unconditional zoom tail has exact finite stabilization

For the optimal (2,3,4) bank at ratio 1/8, [the finite gap list](https://github.com/eliottcassidy2000/math/blob/4663fc9a2bc35fa9e8325df517296f103d3d3500/research/euler-ferrers-nine-ticket-finite-depth-rounding-rate.md) also gives an exact local law without conditioning on infinite attainability. For uniform budgets let Z_h=8^h R_h be the finite deficit on the finest-row scale. Write α=7/9, q=3/8. Then:

* For 0≤x≤α, P(Z_h>x)=1−x exactly, at every h≥1.
* For α≤x≤1, P(Z_h>x)=2/9−q^h(x−α) exactly.
* For x≥α more generally, put
```
F(x)=x−α − Σ_(k>=1) 2·3^(−k) (x−1−(5/9)8^(k−1))_+.
```
Only finitely many summands are nonzero at any fixed x. For all h large enough that x≤1+(5/9)8^h, the tail equals 2/9−q^h F(x) + 8^(−h)(x−1)_+. In that range the rescaled error from the limiting plateau is already stabilized, not just asymptotic.

Proof: the scaled gaps are α (8^h−3^h times), 1 once, and 1+(5/9)8^(k−1) with multiplicity 2·3^(h−k) for 1≤k≤h. A length g contributes 8^(−h)(g−x)_+ to the tail. Below α all 8^h gaps are active and their normalized lengths sum to one. Above α, linearizing the other gaps gives 2/9−q^h(x−α), with corrections q^h times the positive-part sum and an additional 8^(−h)(x−1)_+. The isolated final interval carries the last term. Thus for α≤x≤1 the initial slope is −q^h, and between 1 and 14/9 it is −q^h+8^(−h). After removing that final-interval correction the local stabilization is exact.

This complements [the conditional resolution mixture](https://github.com/eliottcassidy2000/math/blob/8ee8cf2e773e9ec704dd1bb183352c0ff194ee47/research/gilbreath-ferrers-nine-ticket-exact-resolution-mixture.md): the unconditional law is exactly uniform-density near zero despite the changing mixture, then the sparse carry population and one endpoint produce distinct corrections. This is a synthetic budget law.
