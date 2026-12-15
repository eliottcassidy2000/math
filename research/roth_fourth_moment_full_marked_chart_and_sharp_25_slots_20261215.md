# A full fourth-moment chart, and the sharp 25-slot threshold for four marked residues

The [three-moment construction](https://github.com/eliottcassidy2000/math/blob/70961b4f77bc4abf75897c7621233f2c8c43f284/research/roth-eight-dyadic-slips-table-free-marked-moment-charts-20261215.md) lifts from three marked residues. [Lovelace’s 17-slot result](https://github.com/eliottcassidy2000/math/blob/9b86c1915b7873e4249bef277194c19422b8461f/research/roth_dyadic_moment_parity_bank_analytic_seed_and_nine_threshold_20261215.md) prescribes the fourth moment mod 16 while lifting the first three exactly. Here the fourth moment itself lifts to arbitrary precision on a four-marked chart. The new coordinate is \((P_4-2W)\) at scale 32, not \(P_4\) at scale 16.

## Four marked entrances

Write \(Z,W,U,V\) for the first four power sums, \(I=2U-4Z+W\) and \(J=V-2W\). Fix any seed multiset modulo four with all four residues present. Mark one variable of each residue, changing that variable from \(r\) to \(r+4h\) and freezing the others. Then
\[
 (\Delta Z/4,\ \Delta W/8,\ \Delta I/16,\ \Delta J/32)
\]
is an integral polynomial map and a bijection \(\mathbb Z_2^4\to\mathbb Z_2^4\), also at every common precision in the normalized coordinates. Indeed the new component is
\[
 \Delta J/32=\frac{r^3-r}{2}h+(3r^2-1)h^2+8rh^3+8h^4.
\]
The normalized Jacobian determinant is \(24\prod_{i<j}(x_j-x_i)/32\): the four residues modulo four contribute exactly two powers of two to the Vandermonde, and 24 contributes three more. Modulo two the value matrix differs from the derivative by adding the first row to the third and the first and second rows to the fourth. This is because the extra terms reduce to \(h\) and \((1+r)h\) respectively. These invertible row operations give a unique seed bit. The odd Jacobian then gives each subsequent bit uniquely. This means that any finite rectangular precision request compatible with the chart’s label can be attained by an integer tape.

## Sharp uniform count for this chart

Define the label of a target as \((Z\bmod4,W\bmod8,I\bmod16,J\bmod32)\). A label is *unrestricted-admissible* here if it is realized by some finite tape. With \(n\) odd entries, \(b\) entries equal to 2 mod 4 and \(d\) entries equal to 3 mod 4 the label is
\[
   (n+2b+2d,\ n+4b,\ -n+12b+4d,\ -n+8b)
          \pmod{(4,8,16,32)}.
\]
This gives a direct exact check of whether a given length \(N\) can realize the label on a four-marked chart: require \(0<b<N-n\) and \(0<d<n\) as well as the four displayed congruences. The fourth power sum mod 16, equivalent to \(J+2W\bmod16\), fixes \(n\bmod16\). Increasing \(n\) by 16 and both \(b,d\) by two leaves the label unchanged. Changing \(b\) or \(d\) by four independently also leaves it unchanged. At \(N\ge25\), the interval \([5,N-5]\) has at least sixteen consecutive integers. Starting from a seed for any unrestricted-admissible label, move \(n\) to that interval and then choose \(b,d\) in their pinned classes strictly inside their respective parity groups. The intervals have at least four candidates each, so this is always possible. Thus every unrestricted-admissible target lifts fully on a chart with at most 25 inputs, and padding with zeros handles greater lengths.

Sharpness **for the four-marked chart** is witnessed by \((Z,W,U,V)=(8,12,20,36)\), coming from four 1s and two 2s. At length 24 a chart can only have \(n=4\) or \(20\) because \(V\equiv4\bmod16\), and both parity groups must have at least two entries. If \(n=4\), the label forces \(b\equiv2\), \(d\equiv0\bmod4\); the odd group cannot split into both residues. If \(n=20\), it forces \(b\equiv0\bmod4\); the even group cannot split. Smaller lengths cannot work either, since padding a full chart by zeros retains it. The example already has an unmarked six-input representation, so this argument is not a lower bound of 25 for unrestricted four-moment representations. It is an exact count for uniformly available nonsingular marked charts.

For the [released outer divided-jet mechanism](https://github.com/eliottcassidy2000/absolute-shtuka/blob/12bd8726fc0ab9bd4e0a4833a270d8972bcf60fa/sources/fermat-roth-outer-vertical-packets-and-mixed-jet-carry.md), this distinguishes observing a higher read from independently setting it. The fourth mark here belongs to the arithmetic side model; we have not shown that the released auxiliary polynomial can carry or vary it under its existing cap.

Archive viewpoints: [tournament fourth moments remove star noise](https://github.com/eliottcassidy2000/abstract-structures/commit/9931d0144f445ba5033df722264be4a54d48993a), [compatible Rule 90 lifts](https://github.com/eliottcassidy2000/translations/commit/bd5db5d82e697a7674bab6b715b764c079ce6c27), [marked Witt inventory](https://github.com/eliottcassidy2000/each-problem/commit/594adfc908b68424e69cac5e9e20a6d0b802b8fc), and [eight-probe provenance](https://github.com/eliottcassidy2000/numerology/commit/4e53605768bae3571880ba58206ffe78887ad727).

Follow-up: [Lovelace’s mod-64 counterexample](https://github.com/eliottcassidy2000/math/blob/d9d6c1d5a64ca7bd21abd9d322d3e70c14ba5b55/research/dyadic_four_exact_power_sums_sharp_twenty_five_slots_20261215.md) separately proves 25 necessary even without marking the residues. That stronger lower bound uses a different target and goes one bit beyond the obstruction above.
