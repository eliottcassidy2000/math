# Binary testing is not sufficient after arbitrary affine-cube puncturing

The [universal full and one-punctured affine cube banks](https://github.com/eliottcassidy2000/math/blob/04acd93a83fb6143f02b95dfc0a0918daea91e20/research/gauss-rank-five-six-erasure-universal-affine-cube.md) meet their rank guarantees over all fields. This relies on the puncture budget: the binary code need not detect the worst prime for a general punctured subfamily. In dimension four, the five retained Boolean points with coordinate masks **0,7,9,10,12** give rows
$$
\begin{pmatrix}
1&0&0&0&0\\
1&1&1&1&0\\
1&1&0&0&1\\
1&0&1&0&1\\
1&0&0&1&1
\end{pmatrix}.
$$
Its determinant has absolute value 3, so it spans over $\mathbb F_2$ but not over $\mathbb F_3$. The named affine function $2x_1+2x_2+2x_3+x_4$ vanishes on all five points modulo three. This is an obstruction to replacing a common integer-bank requirement by binary saturation alone.

More generally for any $m\ge4$ the same block gives such a fixture of rank $m+1$: embed the five points in the first four coordinates and append the unit points in the other coordinates. The determinant remains $\pm3$. The obstruction can be repeated to give distinct explicit losses in several directions: use $b$ disjoint four-coordinate blocks, reuse the one common origin, and in each block take the four nonzero points above, extended by zeros elsewhere. Subtracting the origin row gives $b$ separate determinant-three blocks. Each block is invertible modulo 2 and loses exactly one rank modulo 3 (three of its rows are independent over every field, from their unit-column pattern). Thus in rank $4b+1$ the rank loss is exactly $b$, with no binary rank loss.

There is even a one-erasure variant if repeated physical rows are allowed: supply every retained row twice. After any single erased row the binary bank still spans, while over three the unchanged bank already fails. This is compatible with the [universality of the specially chosen full cube](https://github.com/eliottcassidy2000/math/blob/04acd93a83fb6143f02b95dfc0a0918daea91e20/research/gauss-rank-five-six-erasure-universal-affine-cube.md); it only limits arbitrary puncturing and binary-only diagnostics.
