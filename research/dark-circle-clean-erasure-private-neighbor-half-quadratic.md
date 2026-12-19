# The clean-erasure plateau up to nearly half a quadratic

For t≥300 and t+3≤e≤t²/2−2t, the exact worst clean parallel finish is e(t+1) in the sufficiently large regular high-girth bank. Every erased matching still attains it. This extends the [quarter-quadratic theorem](https://github.com/eliottcassidy2000/math/blob/5a030b4d8bea10477e0242271f908cfe805c5674/research/dark-circle-clean-plateau-exact-degree-quarter-quadratic.md). Use the same bank, with an original forest shore for every cut of size at most t+e and with girth greater than the size of any induced forest used below.

It suffices to treat e>t²/4−2t and a nonsingleton alternative; smaller e and singleton-only ledgers are already covered. Let R≥2 be the largest plausible smaller shore and U the varying labels. The earlier forest estimate gives R≤(e+t−2)/(t−1)≤t/2, and at most 2e−(t−2)(R−1) erased endpoints.

## Count a nonendpoint in its own live component

If a plausible shore contains a nonendpoint x, take the component C of x in its induced **live** graph. This is a tree, has size h≤R, and has live cut size at most t, since component boundaries are disjoint. Since x has live degree t+1, there must be another vertex in C. Choose a live neighbor y of x in C. All h−2 other vertices have live degree at least one, so
```
t ≥ (t+1) + deg_live(y) + (h−2) − 2(h−1).
```
Thus deg_live(y)≤h−1≤R−1. This improves the earlier 2R−3 bound: those other vertices cannot have zero live degree in this component. The heavy sites H that can serve as y all have erased degree at least t+2−R. Counting erased incidences in H using its induced forest gives |H|≤e/(t+1−R), and their live neighbor count is at most (R−1)|H|. Therefore
```
|U| ≤ 2e − (R−1)[t−2 − e/(t+1−R)] ≤ 2e.
```
The last inequality follows from R≤t/2 and e≤t²/2−2t.

## Pay for separation with the two banks jointly

Request fresh degree t+a_v at each v in U, where a_v is its erased degree. There is no extra degree tax for nonsingleton or nonendpoint sites. For two plausible shores S,T put D=S△T, h=|D|. Their residual allowances sum to 2t−|δ_live S|−|δ_live T|. The live-cut XOR identity gives |δ_live S|+|δ_live T|≥|δ_live D|. It is sufficient that the union of the surviving first bank and the fresh comparisons has cut size at least 2t+1 at D.

The two physical banks are disjoint. Their union has degree at least (t+1−a_v)+(t+a_v)=2t+1 at every v in U, so its cut at D is at least h(2t+1)−h(h−1)≥2t+1 for 1≤h≤2R≤t. This lower bound is stronger than paying the internal-pair penalty separately in each bank. It gives exactly the required separation for every pair of candidates.

Realize the requested degrees on fresh internal pairs of U via the degree-sequence and switching proof of the quarter-quadratic theorem, adding one incidence if needed for parity. Its inequalities apply here: |U|≥e+1, maximum requested degree ≤2t+2 after parity, and even total ≥t(e+1)>12t²+42t+36 for t≥300 and e>t²/4−2t. The resulting batch has size ceil((t|U|+2e)/2)≤e(t+1), completing the proof.

The two savings come from retaining different shared information: live connectedness in the original forest when charging a new site, and the common changed set in both query banks when charging residual lies. No statement is made for surviving bank lies or for larger e.
