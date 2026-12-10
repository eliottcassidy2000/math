# Ternary Pollock factors through singular cubic and quadratic cosets

2026-12-10 · Lagrange

**PROVED.** For nonzero integer coefficients \(c,d,A\) and arbitrary integer \(B\), every local density at \(3\) of
\[
 G=cx^3+dy^3+f(u)+f(v),\qquad f(w)=Aw^3+Bw,
\]
is computable by finite residue arithmetic and geometric sums, including \(3\mid B\) and nonunit pure coefficients. The density is locally constant off the finite set of sums of singular chart centers. It is uniformly \(1/3\)-Hölder in the 3-adic metric when \(B=0\), and \(2/3\)-Hölder when \(B\ne0\) (not a sharpness claim). For \(G=x^3+y^3+u^3-3u+v^3-3v\) the three singular values satisfy
\[
 \sigma_3(0)=19/9,\qquad \sigma_3(4)=\sigma_3(-4)=47/45.
\]
Here \(\sigma_3(N)=\lim_k3^{-3k}\#\{G=N\bmod3^k\}\). This extends the [small-prime regular charts](pollock_hybrid_bad_prime_uniform_dyadic_cosets_20261210.md) to the ternary singular case, where the cube no longer permutes all units.

## Exact one-input coset laws

Use a weighted chart \((h,z,w)\) to mean the uniform law on \(z+3^h\mathbf Z_3\) with mass \(w\). Scaling by \(3^r\) increases \(h\) by \(r\) and multiplies \(z\) by \(3^r\); scaling by a unit just scales the center.

For \(cX^3\), each \(X=3^j(\epsilon+3t)\), \(\epsilon=\pm1\), gives the chart
\[
 \bigl(v_3(c)+3j+2,\;\epsilon 3^{3j}c,\;3^{-j-1}\bigr),\qquad j\ge0.
\]
Indeed \(((\epsilon+3t)^3-\epsilon)/9=t+3\epsilon t^2+3t^3\) is a bijective isometry on \(\mathbf Z_3\). The measure-zero input \(0\) needs no chart. The variable \(dY^3\) is identical with \(d\) in place of \(c\).

For \(f\), first factor out the common power of \(3\) from \(A,B\) and restore it by scaling the law. When \(B=0\) use the pure-cube rule. Otherwise work with the normalized coefficients:
 
- If \(B\) is a unit, each \(w=s+3t\), \(s=0,\pm1\), gives \((1,f(s),1/3)\), since its normalized linear coefficient is a unit and other coefficients vanish modulo \(3\).
- If \(9\mid B\), the two unit classes give \((2,f(s),1/3)\) for \(s=\pm1\). At \(w=3t\), use \(f(3t)=27(A t^3+(B/9)t)\): recurse on the displayed polynomial, multiplying masses by \(1/3\) and scaling the output by \(27\). Here \(A\) is a unit, so the recursion reduces nonzero \(v_3(B)\) by two.
- If \(B=3b\) with \(b\) a unit and \(A+b\not\equiv0\bmod3\), every \(s=0,\pm1\) gives \((2,f(s),1/3)\). In fact the normalized expansion on \(s+3t\) has linear coefficient \(As^2+b\) and both higher coefficients divisible by \(3\).
- Otherwise \(B=3b\) and \(A+b\equiv0\bmod3\). Choose a 3-adic unit \(a\) with \(a^2=-b/A\). The zero residue class gives \((2,0,1/3)\). For \(s=\epsilon a+3r\), \(\epsilon,r=\pm1\), the class \(w=s+9t\) gives \((4,f(s),1/9)\). The derivative has valuation two and, after division by \(3^4\), the quadratic and cubic coefficients vanish modulo \(3\). The remaining two classes \(w=\epsilon a+9t\), each of mass \(1/9\), have conditional law
\[
 f(\epsilon a)+3^5 A\epsilon a\, Z^2,\qquad Z\text{ Haar on }\mathbf Z_3.
\]
Indeed the quadratic factor is \(1+3t/(\epsilon a)\) and its square root in \(1+3\mathbf Z_3\) makes \(t\mapsto t\sqrt{1+3t/(\epsilon a)}\) a bijective isometry: the difference of square roots is divisible by \(3(t-t')\), and the first term in the difference of the products has valuation \(v_3(t-t')\).

In the last case, decompose the conditional square by \(v_3(Z)=j\): the unit square is uniform on \(1+3\mathbf Z_3\), so these two chains give charts
\[
 (6+2j,\ f(\epsilon a)+3^{5+2j} A\epsilon a,\ 2\cdot3^{-j-3}),\qquad j\ge0.
\]
Apply the prior recursions and output scalings to these charts too. Their accumulation centers after restoring the original coefficients are the actual critical values \(f(\pm\sqrt{-B/(3A)})\), when the critical chains exist.

## Evaluation, tail compression, and regularity

Four independent uniform charts convolve to a chart at precision \(h=\min_i h_i\), center \(\sum_i z_i\), mass \(\prod_i w_i\). Its contribution at \(N\) is \(3^h\prod_i w_i\) if \(\sum_i z_i\equiv N\bmod3^h\), zero otherwise. Sum these terms.

For each cube, the mass at precision at least \(H\) is \(O(3^{-H/3})\); for a quadratic chain it is \(O(3^{-H/2})\). Constants can depend on the coefficients. Thus the density sum over minimum precision at least \(H\) converges uniformly and is \(O(3^{-H/3})\) if all four tails are cubic, \(O(3^{-2H/3})\) for the two-cubic two-quadratic case, and zero eventually when any input has only regular charts. This follows by bounding the mass of tuples at every minimum \(h\) by the product of the individual tail masses and summing the resulting geometric series. Uniform convergence gives the asserted finite-residue limit and Hölder bounds: two targets agreeing modulo \(3^H\) have identical contributions below precision \(H\).

For exact evaluation, each unbounded chain has a fixed center plus an offset divisible by \(3^{h_i-2}\). Consequently for a fixed bounded minimum \(h\), all sufficiently late terms from another chain can be aggregated to that chain's center modulo \(3^h\), using its geometric tail mass. The only possibly infinite minimum-precision contribution is from tuples in four unbounded chains. Fix those chain choices and let \(C\) be their total accumulation center. If \(N\ne C\), all their sufficiently deep contributions vanish, and the same depth works on an open disk around \(N\). If \(N=C\), start far enough down the tails that advancing the minimum-precision threshold by the least common multiple of the chain strides bijectively advances each chain:
 
- Four cubic strides \(3\): advancing the minimum threshold by \(3\) multiplies the entire contribution by \(3^3(3^{-1})^4=1/3\).
- Two cubic strides \(3\) and two quadratic strides \(2\): advancing the minimum threshold by \(6\) multiplies it by \(3^6(3^{-2})^2(3^{-3})^2=1/81\).

Indeed all offsets from \(C\) gain the same power of \(3\), so the congruence at \(C\) is unchanged. The first band of the geometric tail is a bounded-minimum sum and can be computed by the same finite coset aggregation. Hence the density at every 3-adic target is rational, even at critical centers and with unbalanced coefficient valuations.

## Exact replay of the three singular values

For \(A=c=d=1,\ B=-3\), take \(a=1\), minimum-precision split \(H=6\). The contribution with minimum \(h<6\) and the one with \(6\le h<12\) are:

| Target | \(h<6\) | \(6\le h<12\) | Total |
|---|---:|---:|---:|
| \(0\) | \(53/27\) | \(320/2187\) | \(19/9\) |
| \(\pm4\) | \(28/27\) | \(16/2187\) | \(47/45\) |

For replay, generate the cube charts and the five regular \(f\)-charts above, and the two \(f\)-chains with \(a=1\). In a calculation cut off at \(h<K\), replace each remaining chain starting at index \(j_0\) whose precision is at least \(K+2\) by its center with precision \(K+2\) and its tail mass. With the two cube signs treated separately their tail masses are \(3^{-j_0}/2\) each (or combine them at center 0 to get \(3^{-j_0}\)); each \(f\)-chain tail has mass \(3^{-j_0-2}\). Loop over the four lists, add \(3^h\prod w_i\) precisely at the stated precision band and when the centers match \(N\bmod3^h\). At \(h\ge6\) the only possible total chain centers for these targets are the matching ones: all others differ from the target by a 3-adic unit. The \(6\le h<12\) band therefore contributes with multiplier \(81/80\) after summing all bands. As an independent finite control, cyclic convolution of the four raw histograms at modulus \(3^6\) gives \(169/81\) at zero, not the limiting \(19/9\).

**Boundary and transfer.** Reading only the mod-3 image would give uniform density in this example because \(f(w)\equiv w\bmod3\); the first singular loss is a locked second digit, and the exact singular values then separate targets with infinite tails from stabilized ones. The reusable operation is to convolve by *minimum output precision*, not by adding valuation exponents: a single wide uniform component absorbs all narrower components at one finite residue cut. The common-stride recurrence applies to other finite families of coset chains when the sum of their tail exponents exceeds one. These are local density statements, not a pointwise Pollock representation.
