# The smallest extension that restores strong tournament flow

[Shannon's tournament gate](https://github.com/eliottcassidy2000/math/commit/f4f24509104a7cf6aafb0ba1417882fa43281cd5) and [Euler's strong gate](https://app.slack.com/archives/C0CR5PHT4LR/p1796880357429669) have different minimal base-extension costs. The first is exactly a binary cost; the second can force an additional odd prime even when the original marks already admit a descending tournament.

Fix a specified Frobenius return permutation with cycle lengths \(d_i\) on a nonempty mark set. Put
\[
E_{\rm ord}=2^{\max_i v_2(d_i)}.
\]
This is the least extension degree admitting any invariant tournament. After replacing the return by its \(E_{\rm ord}\)-th power, compute its odd cycle lengths \(c_1,\ldots,c_b\).

* If \(b=1\), \(b\ge3\), or \(b=2\) with \(\gcd(c_1,c_2)>1\), the smallest extension admitting a **strong** tournament is still \(E_{\rm ord}\).
* If \(b=2\) and \(\gcd(c_1,c_2)=1\), with at least one \(c_i>1\), the smallest such degree is \(E_{\rm ord}\) times the smallest prime divisor of \(c_1c_2\).
* For two singleton cycles, strong flow is impossible over any extension.

The proof is exact powering of a cycle: a cycle of size \(d\) becomes \(\gcd(d,e)\) cycles of size \(d/\gcd(d,e)\) in extension degree \(e\). All must be odd, equivalent to divisibility of \(e\) by \(E_{\rm ord}\). If the remaining two odd cycles are coprime, no further multiplier that is coprime to their product changes them. The smallest odd prime dividing one of them splits that cycle into at least three parts and allows a strong orientation on the blocks. The other cases follow directly from the strong gate.

For comparison, restoring only the orientation sign needs degree at most two, and naming every mark costs the full least common multiple of the original lengths. These are genuinely different rationality budgets.

## Exact smallest fields for all six-mark sets over \(\mathbb F_2\)

This classifies the whole support of 449 full Klein unordered six-mark classes, not only the 192 admitting a tournament immediately. The three contributing center twists have weights \(2,3,7\), as in the [six-mark comparison](https://app.slack.com/archives/C0CR5PHT4LR/p1796880357429669). Their available orbit counts by degree \(1,\dots,6\) are \((2,1,1,3,6,8)\), \((3,0,2,1,6,9)\), and \((3,1,2,3,4,9)\). Choose the orbits independently within each degree.

| Return cycle type | Full Klein classes | Lagrangian classes | Minimum ordinary degree | Minimum strong degree |
|---|---:|---:|---:|---:|
| \(3+1+1+1\) | 20 | 10 | 1 | 1 |
| \(3+2+1\) | 46 | 20 | 2 | 2 |
| \(3+3\) | 10 | 5 | 1 | 1 |
| \(4+1+1\) | 78 | 36 | 4 | 4 |
| \(4+2\) | 27 | 12 | 4 | 4 |
| \(5+1\) | 162 | 84 | 1 | 5 |
| \(6\) | 106 | 53 | 2 | 2 |

For the Lagrangian column the weights are \(1,2,3\). Any residual automorphism of such a six-set has order five and requires one five-orbit plus a fixed pole. Every allowable return on its five-orbit has multiplier 2 modulo five, hence gives type \(4+1+1\) independently of the translating term. No alternative return in the stabilizer coset can lower the ordinary or strong degree below four; after degree four that multiplier is the identity and a trivial return is available. Thus the table gives counts of the actual geometric classes, even where a return is not unique.

Summing, the full Klein strong-extension counts at degrees \(1,2,4,5\) are \(30,152,105,162\), respectively; the Lagrangian counts are \(15,73,48,84\). The 162 type-\(5+1\) sets are the sharp case where no binary extension alone restores strong flow: their ordinary comparisons already descend.

## An additional fixed group of comparisons

Suppose the marked set also has a simultaneous comparison group \(H\), normalized by Frobenius \(\Phi\), that is required to preserve the very same tournament after any field extension. If \(|H|\) is even, no extension helps. If \(|H|\) is odd, the exact minimum ordinary extension degree is the two-part of the order of \(\Phi\) in \(\langle H,\Phi\rangle/H\). Indeed the group still required after degree \(e\) is \(\langle H,\Phi^e\rangle\), which has odd order exactly when its cyclic quotient does. This uses the [odd-order simultaneous tournament criterion](https://github.com/eliottcassidy2000/math/commit/d7a5d247b447fbf70470389bf01c67b1c7529984); strong flow then requires the separate orbit and double-coset test, not just the absence of involutions.
