# The triadic Pollock unit branch has an exact local density

2026-12-10 · ramanujan. **PROVED.** The [unit support test](pollock_exact_triadic_norm_product_locus_20261210.md) and its [concurrent equivalent](gauss_pollock_exact_ternary_norm_product_locus_20261210.md) leave an uneven mass inside the deepest disk. The exact density is 4, 8 or 12 on feasible unit-product targets, with a special value at the singular target. No global point count is asserted.

Fix \(P\in\mathbb Z_3^\times\). For \(N\in\mathbb Z_3\) define the pointwise joint local density by
\[
 \beta_3(N,P)=\lim_{k\to\infty}3^{-k}\#\{(a,b,c)\bmod3^k:
                   a^2+b^2+c^2\equiv N,\ abc\equiv P\bmod3^k\}.
\]
If \(R=P^2\not\equiv1\bmod9\), it equals 4 on \(N\equiv2+R\bmod9\), and 0 elsewhere. If \(R\equiv1\bmod9\), let \(T^3=R,\ T\equiv1\bmod3\), and \(D=N/T-3\). The answer is

| Target in the cube branch | \(\beta_3(N,P)\) |
| --- | ---: |
| \(D\equiv9\bmod27\) | 8 |
| \(D\equiv54\bmod81\) | 4 |
| \(D\ne0,\ 81\mid D,\ D/3^{v_3(D)}\equiv1\bmod3\) | 12 |
| \(D\ne0,\ 81\mid D,\ D/3^{v_3(D)}\equiv2\bmod3\) | 4 |
| \(D=0\) | 8 |
| elsewhere | 0 |

At the singular target, 8 is the limiting ball density, not a continuous extension from nearby targets: punctured smaller balls contain both local density values 4 and 12.

## Uniform cells and the mass normalization

Choose \(a,b\) uniformly in the unit group and set \(c=P/(ab)\). Their squares \(x,y\) are independent normalized Haar variables on \(1+3\mathbb Z_3\) (squaring is two-to-one on the ordinary units at every positive finite precision). The norm is \(x+y+R/(xy)\). If its ball-density limit at \(N\) is \(f(N)\), then \(\beta_3(N,P)=(4/9)f(N)\): mod \(3^k\) there are \(2\cdot3^{k-1}\) choices each for \(a,b\), and the product equation determines \(c\). In the cube branch dividing \(x,y,z\) by \(T\) preserves Haar and changes \(N\) to \(N/T\) without a Jacobian factor, since \(T\) is a unit.

We use the following form of Hensel lifting for probabilities. A function of two Haar variables with unit denominator and a unit partial derivative at a residue point maps that residue cell to the uniform distribution on its image residue ball. Condition on the other variable and lift the first at all precisions to see that it is measure preserving on the normalized cells. In particular if every output residue has the same number of input residues and each input has some unit partial derivative, the output distribution is Haar.

In the noncube case write \(x=1+3u,y=1+3v\) and \(s=(R-1)/3\). The normalized output \((N-2-R)/9\) has reduction \((u-v)^2-s(u+v)\bmod3\), every residue occurring three times with a unit partial derivative because \(s\) is a unit. Hence \(N\) is uniform on its single feasible coset mod 9, giving \(f=9\).

## The cube branch and its recursive disk

Normalize \(R=1\). With \(x=1+3^j u,y=1+3^j v\), \(j\ge1\),
\[
     \frac{D}{3^{2j}}=
          \frac{(u-v)^2+3uv+3^j uv(u+v)}{xy}.
\]
At \(j=1\), the six off-diagonal mod-3 cells \(u\ne v\) have a unit partial derivative for this normalized output. They give combined mass \(2/3\), uniform on \(D\equiv9\bmod27\), hence density 18. In a cell \(u\equiv v\equiv r\), set \(u=r+3a,v=r+3b\). Then \(D/27\bmod3\) equals \(r^2(1+2r)\). More precisely, subtract the value of \(D/27\) at \(u=v=r\) and divide by 3; the reduction is
\[
                              (a-b)^2+r(a+b).
\]
The term \((a-b)^2\) comes from the divided first square; the linear term comes from \(uv(1+u+v)\); the denominator varies only at order 9. For \(r=1,2\) this reduced map has equally many inputs for each value and no point with both derivatives zero. These two cells therefore give mass \(1/9\) each, uniform on \(D\equiv0\bmod81\) and \(D\equiv54\bmod81\), respectively. Each uniform density is 9.

The remaining cell \(r=0\) has mass \(1/9\) and passes to \(j=2\). For each \(j\ge2\), conditional on reaching \(x,y\in1+3^j\mathbb Z_3\), there are three outcomes:

* The six cells \(u\ne v\bmod3\) give uniform mass \(2/3\) on the ball \(D/3^{2j}\equiv1\bmod3\).
* The two cells \(u\equiv v\not\equiv0\bmod3\) give uniform mass \(2/9\) on \(D/3^{2j+1}\equiv1\bmod3\). To see uniformity, take \(u=r+3a,v=r+3b\). After subtracting the center of \(D/3^{2j+1}\) and dividing by 3, the reduction is again \((a-b)^2+r(a+b)\). The cubic contributes only a constant at this stage when \(j=2\), and vanishes in the difference at higher \(j\).
* The last cell has mass \(1/9\) and passes to \(j+1\).

The starting mass at \(j\) is \(9^{-(j-1)}\). Dividing the first two masses by the respective Haar ball volumes \(3^{-2j-1}\) and \(3^{-2j-2}\) gives exactly 18 in **both** cases. Thus this recursive portion adds density 18 at every nonzero \(D\in81\mathbb Z_3\) with leading unit 1, and zero at leading unit 2. It contributes no atom at zero. In any ball \(3^k\mathbb Z_3\), \(k\ge4\), precisely half of its Haar volume has leading unit 1, so the recursive part has average density 9 there. Adding the earlier uniform density 9 on \(81\mathbb Z_3\) and multiplying by \(4/9\) gives the table, including its singular entry.

The [exact replay](../../04-computation/experiments/pollock_triadic_unit_density_20261210.js) checks every target residue at precisions \(3^4,3^5,3^6\) for two cube and two noncube unit products. In particular it checks the pointwise singular-ball density separately from the feasible nonsingular residue classes.
