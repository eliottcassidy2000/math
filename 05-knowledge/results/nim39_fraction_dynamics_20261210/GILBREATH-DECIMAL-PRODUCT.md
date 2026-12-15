# A last digit can invert any single site and miss an entire Gilbreath exchange

**PROVED.** For an odd number $m$ of decimal units, raising every factor but one to the **fifth** power makes the product detect any common shift divisible by ten at the first possible decimal place. This keeps the raw product modulo 40 on every input, including the [two relative bits, deck choice and decimal carry](DECIMAL-SHEETS.md). Among positive monomials preserving that residue universally, these are the minimum total degree solutions. For even $m$ this combination of requirements is impossible.

A pair of consecutive-prime windows gives a sharp warning. The ordinary product is reversible with any one factor hidden and the others fixed. Yet it loses a whole digit on a simultaneous three-site displacement that crosses the Gilbreath threshold.

## The actual exchange

Use the [four-gap sign chamber](../../../research/gilbreath_four_gap_full_sign_chambers_mod10_sharp_84_20261215.md). Up to simultaneous reversal, the two gap lists are
$$
        (a,b,c,d),\quad(d,b,c,a),\qquad 0<h=d-a<c-b<b-d.
$$
Their final heights under successive absolute differences are $(c-b)-h$ and $(c-b)+h$. If both lists of prime residues agree modulo ten, then $10\mid h$. For a window $p_0,\ldots,p_4$ above five, use the three **aligned** labels
$$
             u_i=p_i-p_0+(p_0\bmod10),\qquad i=1,2,3.
$$
Each is a decimal unit with the original ending. In the other window all three aligned labels change by **exactly** $h$. Alignment is needed for a guarantee, since the starts themselves may differ by a multiple of ten.

**FINITE-EXACT.** The following two intervals have exactly the five primes displayed in each.

| | First | Second |
|---|---|---|
| Primes | 316424683, 316424687, 316424737, 316424809, 316424833 | 164899223, 164899247, 164899297, 164899369, 164899373 |
| Gaps | 4, 50, 72, 24 | 24, 50, 72, 4 |
| Next row | 46, 22, 48 | 26, 22, 68 |
| Next row | 24, 26 | 4, 46 |
| Final | **2** | **42** |
| Aligned interiors | 7, 57, 129 | 27, 77, 149 |
| Ordinary product modulo 100 | 71 | 71 |
| Product with exponents $(1,5,5)$ modulo 100 | 51 | 11 |

Both have the ordered endings $(3,7,7,9,3)$, the common comparison word **++− / −+ / +** and the same gap multiset with its maximum in the same position. Even the **unaligned** interior products both end in 71. The raw gaps yield the heights shown. In the half-gap convention the two final values are 1 and 21. This is a local obstruction to inferring a threshold from the listed data. Neither window determines the first failure of the prime wall.

Here the first triple modulo five is $(2,2,4)$. The sum of its three pair products vanishes modulo five. Expanding the change of the ordinary product gives
$$
             h\big(\sigma_2(u)+h\sigma_1(u)+h^2\big).
$$
The bracket supplies a missing factor five, while $h=20$ already has two factors of two. More generally for triples of units the bad residues at five are precisely the permutations of $(r,r,2r)$ modulo five. Indeed the reciprocal sum has to vanish. Three different nonzero elements of $\mathbf F_5$ cannot sum to zero since the fourth is nonzero, and three equal ones cannot either. Solving with two equal terms gives the formula.

## The full classification

For positive exponents $e_1,\ldots,e_m$ set $M_e(u)=\prod_i u_i^{e_i}$. Require detection for **every** integer vector of decimal units and **every** nonzero shift $h$ divisible by ten. Write $\nu_{10}(h)=\min(v_2(h),v_5(h))$.

**PROVED.** The following are equivalent.

* The change $M_e(u+h\mathbf1)-M_e(u)$ has decimal valuation exactly $\nu_{10}(h)$ in all these tests.
* The exponent sum is odd, and exactly one exponent is nonzero modulo five.
* The change preserves both valuations separately, for every such $u,h$.

Indeed divide the change by $h$. Modulo 2 and modulo 5 the resulting integer is
$$
                       M_e(u)\sum_i e_i/u_i .
$$
At two this is the parity of the total weight. At five a single nonzero summand always works. With no summands it vanishes, and with two or more we can choose nonzero summands summing to zero by using pairs $(1,-1)$ and, for odd size, one triple $(1,1,-2)$. Choose the $u_i$ by inversion and CRT. This proves sufficiency for both valuations. To see necessity even for decimal precision alone, if the test at two fails use $h=5\cdot10^k$, $k\ge1$. If the test at five fails use $h=2\cdot10^k$. Each time both valuations of the change are at least $k+1$ despite $\nu_{10}(h)=k$.

Preservation of the ordinary product modulo 40 for all inputs is equivalent to $e_i\equiv1\bmod4$ for each $i$. The unit group has exponent four, attained at 3, and all but one input can be set to one. Combining the conditions forces odd $m$. The least allowed weight divisible by five is five itself, giving degree $5m-4$ and just the $m$ choices of exceptional site at the minimum. Equivalently, for odd $m$ one can recover the shifted coordinate to first order by letting the derivative at five ignore all other sites. Even $m$ would lose the binary part in the common direction.

For the displayed chamber this means that given both candidate gap words and the starting residue, the suffix of the weighted product at width $1+\nu_{10}(d-a)$ always selects the right word. Every smaller width is useless for any function only of the individual labels modulo that power. If the displacement is unknown in size, this statement alone sets no uniform bound on the width. It does not prove that a surviving winner incurs a payment.

Run **python3 -B gilbreath_decimal_product.py** for trial division throughout both intervals, the sign words and products, and a finite illustration of the classification. No minimality of the locations of the prime windows is claimed.
