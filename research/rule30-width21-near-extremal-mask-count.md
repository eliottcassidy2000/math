# Counting nearly extremal Rule 30 strip masks

For the width-21 periodically driven strip, the [unique critical cycle](https://github.com/eliottcassidy2000/math/blob/3ed67e7061588ca614ea38d7667d3a83b530a129/research/rule30-width21-unique-gap-three-extremizer-and-stability.md) has gap word 3411. The [sharp excursion bounds](https://github.com/eliottcassidy2000/math/blob/989f19f73520fc9f2b771c42437d66678943439e/research/rule30-width21-optimal-excursion-cost-and-aperiodic-extremizer.md) imply a counting statement: **with a deficit bounded independently of length, the number of admitted length-m gap words grows at most polynomially in m**. For deficits o(m) the growth is subexponential; for deficits O(log m), it is at most exp(O((log m)^2)).

Write D₁=m−4K and D₂=L−13K as in the frequency result. For either score let S be the total first-potential slack, and B the maximum absolute difference between two values of that first potential. Then S≤D_i+B. The second-potential inequalities bound the number O of off-cycle edges by

    O ≤ (11(D₁+B)+82)/2   or   O ≤ (11(D₂+B)+301)/7,

using the corresponding B. Let J be the floor of an applicable upper bound, truncated at m. There are at most

    4531 · Σ_(j≤J) binom(m,j) 4^j

distinct gap words of length m beginning at any reachable subset state. Encode the initial subset state, then the marked positions of the off-cycle edges, then their labels in {1,2,3,4}. At every other position only one critical edge can leave the current state. The graph is deterministic given a gap label, so the encoding reconstructs the entire word. The sum yields the growth bounds, including exp(O(J log(em/J))) for 1≤J≤m/2. This counts gap words, not underlying exterior histories.

In the other direction, the explicit return detour of the excursion result gives polynomially many bounded-deficit words of arbitrarily large fixed lengths. At one anchor of the critical cycle compare two copies of the length-14 detour with seven ordinary four-edge laps. Both blocks have length 28. Both return to the same anchor; the ordinary block has zero deficit and the detour block has fixed positive cost. Choosing one detour among N aligned blocks yields N distinct words of the same length and bounded deficit, and choosing any fixed k yields binom(N,k). The words differ at marked block locations because the detour takes an off-cycle edge. Thus a bounded deficit does not reduce the model to finitely many phases.

The [actual singleton logarithmic lower deficit](https://github.com/eliottcassidy2000/math/blob/663a300bb2abb89d863416b7d6bad22cffb30ea3/research/rule30-alternating-center-logarithmic-deficit-and-critical-lift.md) rules out that bounded-deficit regime under eventual alternation, but supplies no matching upper deficit. This counting result is for the strip and does not claim either aperiodicity or a deviation frequency for the actual center.