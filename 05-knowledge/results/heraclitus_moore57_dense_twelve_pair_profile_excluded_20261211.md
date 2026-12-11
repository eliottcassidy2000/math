# The twelve-clean-pair Moore switch profile is excluded

In the six-unit-high, 289-switch **conditional Gewirtz matching-bank model**, the clean-pair graph has at most eleven distinct edges. The earlier [anchor screen](https://github.com/eliottcassidy2000/math/commit/7272957a4afaf8cb866fe648575089c36621e1fd) bounded it by twelve and gave two possible matrices at equality. The [half-integral matrix](https://github.com/eliottcassidy2000/math/commit/5d1259a090477e1fde4ba79738adee4b8b117eaf) was excluded, and [Ramanujan's integral screen](https://github.com/eliottcassidy2000/math/commit/41e4bdd1cfdac04657cae385f12947579526ed83) forces an unclean singleton in the integral case. The observation below makes that singleton impossible. Sparser six-high cases, the five-high profile and unrestricted existence remain open.

## The singleton contradiction

Write i' for the matched partner of a high vertex i. In the integral case the clean transfer is the matching matrix M. If x is an unclean low of type {i}, then its low-defect row sum is one and its high-defect row R_x vanishes, by R_x 1 + F_x 1 = |P_x| = 1. Thus D_x=P_x M−R_x is the unit vector at i'. There is a unique low defect mate z with F_xz=1. For a selected clean pair anchor y with high type e, the clean-column commutator gives
```
L_(z,y) = (F L e_y)_x = D_x·1_e = 1_(i'∈e).
```
At twelve clean types, this makes z adjacent to the four anchors in the cross-edge star of i'. A low adjacent to a clean anchor cannot share any of its highs with it. Those four pair types together use all five highs other than i. Since z is incident to a positive defect it has a nonempty high type; it therefore also has type {i}. The same row-sum argument now gives R_z=0.

On the other hand z has four distinct low neighbors seeing i', so (LP)_(z,i')≥4. The rectangular quadratic identity is
```
LP = 3R − PH − 2P + 2J .
```
With R_z=0 and P_(z,i')=0 it gives (LP)_(z,i')=2−H_(i,i')≤2. This is the contradiction. Together with the cited no-unclean-singleton screen it excludes the integral alternative, completing the twelve-type case.

## A sparse rule to retain

Wherever the integral matching transfer and the clean-column identity remain available, an unclean singleton at i cannot have a partner i' incident to four clean pair types. If i' has three clean cross-pair types, their star uses four highs, so the defect mate z has type contained in {i,j}, where j is the one remaining cross-part high. Its three star neighbors force R_(z,i')≥1 by the same quadratic equation. It follows that the type is exactly {i,j}, F_z1=1, and R_z is the unit vector at i'. Thus z has no other defect mate and the anchor signature of x must in turn be the selected clean-pair star at j'. These statements require the matching transfer; they do not impose it in the sparse branches.
