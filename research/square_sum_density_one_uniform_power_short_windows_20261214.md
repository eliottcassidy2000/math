# Density one in power-short moving windows for the same infinite port bank

[Fermat's density-one theorem](https://github.com/eliottcassidy2000/math/blob/8ae8167166ef4a4171f7dc13e327c6394b207211/research/square_sum_fixed_nonsquare_centers_sharp_coefficient_one_20261214.md) deletes each root having a smaller partner. The same fixed independent bank has density tending to **one uniformly in moving intervals** (X,X+H] with X^(39/40)≤H≤X, for every fixed positive integer center C with D=2C nonsquare. This supersedes the lower coefficient from the [large-factor short-window construction](https://github.com/eliottcassidy2000/math/blob/99e1acb0e23ef745c0bbd9daba2fa5bbc81623ff/research/square_sum_infinite_bank_uniform_short_windows_20261214.md), by a different method. No uniformity in C is asserted.

## A discrepancy estimate that survives the moving window

Fix one of the marked classes r mod q in the Fermat argument and let G(w)=((qw+r)²−D)/T be its primitive irreducible quadratic with positive discriminant. All the marks, q and T are fixed while X tends to infinity. For this exact G, [Ngo's Theorem 1.1](https://arxiv.org/html/2107.13301#S1) with level N=1 bounds the Fourier sum over roots for moduli n in a dyadic interval of size X by
```
 ≪_(G,ε) (X^(12/13) |h|^(1/13)+|h|) X^ε   (h≠0).
```
Summing dyadic intervals gives the same bound for arbitrary prefixes n≤Z with Z≍X and hence intervals with endpoints ≍X. Erdős–Turán with frequency cutoff floor(X^(1/14)) yields uniform root discrepancy O_G(X^(14/15)): the N/K term is O(X^(13/14)), the largest first Fourier term after summation is O(X^(13/14+ε)), and the second contributes O(X^(1/14+ε)). Choose ε<1/210. The underlying root-count sum for G is λ_S Z+O_(G)(√Z log(2Z)), by the same 1*χ hyperbola, square-index convolution and fixed local factors as in the [marked first moment](https://github.com/eliottcassidy2000/math/blob/8ae8167166ef4a4171f7dc13e327c6394b207211/research/square_sum_fixed_nonsquare_centers_sharp_coefficient_one_20261214.md). The fixed local correction factors have coefficients absolutely summable at every positive real exponent. Thus any rectangle in (n/X, root/n), with the n coordinate bounded away from zero on a fixed compact interval, has the expected λ_S X times its area with uniform error O_G(X^(14/15)).

For fixed c|T, take n in (αX/c,βX/c]. A normalized root u determines an admissible translate j iff
```
 (X−r)/(qn) < u+j ≤ (X+H−r)/(qn).
```
Only O_(q,c,α)(1) integers j can matter. The two boundaries as functions of n/X are uniformly Lipschitz because H≤X and n/X≥α/c. Partition the n/X interval into O(X^(1/30)) vertical strips, bracket these regions by rectangles and sum. The total boundary-area error is O_G(X·X^(−1/30)) and the sum of discrepancy errors is O_G(X^(1/30+14/15))=O_G(X^(29/30)). Summing over c|T leaves that exponent unchanged. Integrated in u, the multiplicity of translates is H/(qn), so the main term for each c is exactly λ_S (H/q) log(β/α). As 29/30<39/40 this is the same conditional incidence mean per root as for prefixes, with an o(1) error *uniformly* in the moving window. This uses no level uniformity in the marked polynomial.

## Use the marked loss before passing to the limit

The fixed-q exceptional classes of valuation at least K have evenly bounded fraction in (X,X+H], since H tends to infinity. Transfer the same conditional Markov bound and square-root average from Fermat's proof. For every fixed finite split set S and fixed K, take X→∞ first, using the uniform window error. Send K→∞ next and enlarge S last. The product ∏_(p∈S) E sqrt((1+V_p)/E_p) tends to zero, exactly as in the prefix proof. Thus o(H), uniformly, of the roots in the interval have a divisor in (αX,βX]. For any contact at a∈(X,X+H] with b<a, the divisor z−b=(a²−D)/(z+b) lies in (X/4,2X] for large X, so the deleted larger endpoints are included in this o(H) exceptional set. This proves the claim for the same single orientation bank.

Combining with [the sparse edits giving a consecutive run at every dyadic scale](https://github.com/eliottcassidy2000/math/blob/b654f5bb5416dbb65ae31c931cfd906927ebeadf/research/square_sum_block_every_dyadic_scale_density_preserving.md#consequence-of-the-density-one-theorem) is valid: its O_ε(X^(2/3+ε)) edits through 2X are o(H) on these windows. The bank can thus have both properties. No leaf-height estimate or rate for the split-product limit is claimed.
