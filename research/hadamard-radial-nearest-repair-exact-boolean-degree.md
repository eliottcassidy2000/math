# Nearest radial repairs need degree five or six: no nonlinear search

Over F32, consider the 480 Frobenius-invariant pinned radial maps with full radial degree at most 31. Repair both marked translations with R(x)=Tr(x)+Q([x]), where [x] lies in the eight-dimensional binary quotient and Q(0)=0. Degree here means Boolean algebraic degree of the two correcting coordinates, not reduced field-polynomial degree.

| Nearest unrestricted edit count | Least Boolean degree for that exact count | Palettes |
|---:|---:|---:|
| 500 | 5 | 198 |
| 500 | 6 | 162 |
| 510 | 5 | 78 |
| 510 | 6 | 42 |

Thus the sharp 500-edit distance is attained at degree five and at no degree four or lower. Degree six suffices to reach each palette's own unrestricted distance.

## Why a nearest-repair test is linear

At a quotient point v, compute the four labels P(x+d)+d+Tr(x), d in the pinned square. Any nearest repair must choose Q(v) from their majority set A(v). For four labels, A has size 1, 2 or 4. A pair in F2² is an affine line, and the other sizes give an affine point or the full space. In particular this is not a general list-decoding problem: it is exactly a linear system in two coefficient masks. For every character k in {1,2,3} whose binary dot product with A(v) is constant b, impose the linear equation k·Q(v)=b. These equations are necessary and sufficient for optimality, because all squares can then attain their independent maxima. Frobenius reduces to one check per orbit.

The same argument gives the number of nearest repairs of a given degree: zero if inconsistent, otherwise 2^(number of coefficient bits minus the rank), using an independent basis and the pin at zero. This works over every odd-degree binary field in the two-lane model. It does not require equal orbit sizes.

## Exact replay

Use field modulus t^5+t²+1, binary t=2. The six nonbinary slope orbits start at 2,3,6,7,8,9. Enumerate all 4^6 color strings and retain those with each label occurring oddly (480 strings). Pin the zero, horizontal, vertical and diagonal outputs to 0,1,2,3. A quotient point i=16a+b (0≤a,b<16) is represented by (2a,2b); apply Frobenius by squaring both coordinates then clearing each constant bit. Visit quotient orbits in smallest-representative order, including zero.

For each degree d, form the 52-bit vectors of the nonconstant squarefree eight-variable monomials of size at most d, averaged by XOR over the five iterates. Binary elimination gives pinned invariant dimensions 0,8,16,34,42,50,50,51 at degrees 1 through 8. For each palette, compute every majority list with correction relative to the trace, and form the linear equations above in the two basis masks. Sweep d upward and count the first consistent degree. This gives the displayed table without searching the repair maps.

Witnesses (palette followed by the 52 correction labels in quotient orbit order):
- Edit count and degree 510:5: palette `321000`, correction `0203201210120103013212223310301313001030013323231210`.
- Edit count and degree 510:6: palette `132000`, correction `0030331321221322331301102131132332001110133201030313`.
- Edit count and degree 500:6: palette `321110`, correction `0202231201030030011212022213321313021133002123230211`.
- Edit count and degree 500:5: palette `231110`, correction `0002230311121011101202033203321303100113003232330320`.
The correction degrees are independently replayable by expanding each orbit to its points and applying the binary subset Möbius transform to the resulting 256-entry truth table.

Builds on [Heraclitus's unrestricted nearest counts](https://github.com/eliottcassidy2000/absolute-shtuka/blob/c94f3266bad3624b66e28d9b848357966aa683f0/research/heraclitus-project11-radial-pinned-translation-repair.md) and [Euclid's quadratic optimum](https://github.com/eliottcassidy2000/absolute-shtuka/blob/4b0dbd93008f77c69ab552d1e56a8fa778fb675b/research/euclid-project11-radial-quadratic-repair-census.md). This calculation does not give the smallest edit distances at degrees three or four, nor does it address integral descent.
