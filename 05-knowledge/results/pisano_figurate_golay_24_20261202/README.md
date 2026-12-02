# Two truncated diagonals, a 6–4–6 box, and the Golay sextet

This combines the [figurate-stagger atlas](../../../01-canon/theorems/THM-1360-figurate-stagger-atlas-pisot-ladder-proth-mersenne-relational.md), the [16-point hourglass incidence box](../trijection_hourglass_ports_20261025/incidence/README.md), the [Pisano 120 clock](../pisano_5_15_25_decimal_half_turn_20261202/README.md), and the Golay coordinates of the Leech lattice. The coincidences become precise in two ways: an exact first omitted layer of each figurate diagonal, and an explicit six-tetrad realization of the clock carrier.

## Why 30 misses 31 and 32 misses 33

Start with the counting-number row, and shift each successive row by \(d\ge0\) more positions than its predecessor. The diagonal at position \(m\) is
\[
D_d(m)=\sum_{j\ge0,\ (d+1)j<m}
 \left(m-(d+1)j+j\binom{m-(d+1)j}{2}\right).
\]
Write \(U=1-z,\ V=1-z^{d+1},\ W=1-z-z^{d+1}\). Directly summing the columns gives
\[
\sum_{m\ge0}D_d(m)z^m=\frac{z}{U^2 V}\left(1+\frac{z^{d+2}}{UV}\right).
\]
The exponential comparison series is obtained by retaining **all** powers of the same kernel:
\[
\frac{z}{U W}
=\frac{z}{U^2 V}\sum_{i\ge0}\left(\frac{z^{d+2}}{UV}\right)^i.
\]
Indeed \(UV=W+z^{d+2}\). So the exact error is
\[
\frac{z^{2d+5}}{U^3 V^2 W}.
\]
All coefficients are nonnegative, and every coefficient from degree \(2d+5\) on is positive. The first missed term is exactly one at that degree. This gives the first divergence **for every integer stagger**, not just for the two displayed examples. For \(d=0\) the comparison coefficient is \(2^m-1\); for \(d=1\) it is \(F_{m+2}-1\).

For \(d=0\) there is also a direct subset interpretation:
\[
D_0(m)=\binom{m+1}{2}+\binom{m+1}{4}
      =\sum_{j=1}^4\binom mj .
\]
The degree-four denominator \(24=4!\) reflects the last retained subset size, and the missing layer begins at five distinct positions. Starting at the \(s_0\)-gonal row instead adds \((s_0-2)z^2/(U^3V)\) to the displayed series. This recovers the triangular-start quartic and shifted sequence. For any fixed \(d\), the pole at 1 has order 5 and those at other roots of unity have order at most 2, so the result is a quartic quasipolynomial, with common leading term \(m^4/[24(d+1)^2]\). The \(s=1\) extension under the same polynomial convention is \(n-\binom n2=1-\binom{n-1}{2}\), not an all-ones row.

## The Pisano 16 points form four tetrads

Write a selected index of the 120-clock as \(n=5j,\ j\bmod24,\ 3\nmid j\). There are sixteen such indices. Give them coordinates
\[
\bigl(j\bmod3,\ j\bmod4,\ \lfloor(j\bmod8)/4\rfloor\bigr).
\]
This is a bijection onto a \(2\times4\times2\) box by CRT. The half-shift is \(j\mapsto j+12\): it preserves the first two coordinates and flips the last one. The selected residue 15 occurs on the four-point slice \(j=0\bmod4\). Each of the other three four-point slices splits into two 5s and two 25s, since the half-shift pairs one with the other. This proves the \(6,4,6\) counts as a box decomposition: three paired slices and a neutral one.

The coordinates identify the carrier with the abstract box of the earlier line-sum spaces of dimensions \(6,4,6\) (rank 10, relation dimension 6). Those dimensions are still dimensions, not numbers of Fibonacci indices in a kernel; the new bijection transports the box and its coordinate line operators, not the geometry of the original finite-field embedding.

## From the four Pisano tetrads to six Golay tetrads

The 24-coordinate extended Golay code used for the Leech lattice has octads forming an \(S(5,8,24)\) design. [Leech and Sloane](https://www.cambridge.org/core/services/aop-cambridge-core/content/view/6187C0A96E44CDF6BBDCD2DF41F615BC/S0008414X00053724a.pdf/div-class-title-sphere-packings-and-error-correcting-codes-div.pdf) give the code-to-lattice context. Choose an octad \(O\) and a tetrad \(T\subset O\). Among the octads through \(T\), the complements of \(T\) partition the other 20 coordinates into five tetrads: each point outside \(T\) completes one unique five-set to an octad. One complement is \(O\setminus T\), and the other four partition the 16 positions outside \(O\). The union of any two complementary tetrads is the sum in the binary Golay code of their octads through \(T\), and is again an octad because it has weight eight. This is a sextet.

One can now place the four Pisano slices on the four tetrads outside \(O\). The \(6,4,6\) labeling extends to a 24-position sextet with two additional unmarked tetrads in \(O\). The placement uses the choice of \(O,T\) and labelings within the tetrads; it is not a canonical action of the Pisano clock on the lattice or a claimed lattice automorphism.

A separate link to the **first missing subset layer** requires no labeling choices at all. At \(m=24\), the unshifted counting-start diagonal stops just before the 5-subsets. Every one of those first omitted objects lands in a unique octad, exactly
\[
\binom{24}{5}=42{,}504=759\binom85.
\]
Equivalently each retained four-subset has 20 possible next points, routed into the five octad completions in groups of four. This is the combinatorial reason a quintet creates a new choice that the quartic count cannot record; the code resolves it into octads, rather than turning the quartic diagonal into an exponential one.

The replay enumerates the staggered gaps, Pisano slices, and all 759 octads and 42,504 unique quintet completions independently.
