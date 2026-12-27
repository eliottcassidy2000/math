# Why translating the four primes selects the Moore gaps

**PROVED in this note.** The integer result uses unique factorization and elementary congruences. The algebraic independence conclusion uses a [CITED logarithm theorem](#exact-use-of-schanuel). Both parts apply at every integer translate with smallest entry at least 2.

## Which arrows reverse?

There are three choices of vertices here. The direction matters.

* On positive integers take the ordinary parent-to-output arcs of [THM-362, natural operation graph shadows](../../../01-canon/theorems/THM-362-natural-operation-graph-shadows.md). A loopless additive arc is $x<z$. A multiplicative arc is $x<z$ with $x\mid z$. The latter is a subgraph in the **same** direction. Indeed $xy=x+x(y-1)$. This replacement changes the other parent.
* With distinct positive summands and distinct nonunit factors, as in [the valuation chart](../summand_multiplicand_growth_20261111/VALUATION_CHART.md) and [THM-2422, operation fibres](../../../01-canon/theorems/THM-2422-operation-fibres-summand-closure-and-twin-center-ancestry.md), the missing product arcs are exactly $x\to2x$ for $x\ge3$. Here $x(2-1)=x$ repeats a summand. The first example is $3\to6$. Conversely $1\to2,2\to4$ cannot come from strict products. A full event with both parents retained has a different inclusion test again.
* On **unordered pairs** of distinct positive integers, compare two pairs by increasing sum and separately by increasing product. Leave an equality unoriented. This is an explicit comparison of the two readings proposed in [HYP-3003, Farey basis merge](../../../05-knowledge/hypotheses/HYP-3003-summand-multiplicand-farey-basis-merge.md). Here a genuine reversal is possible.

For the last comparison let the higher sum exceed the lower by $h>0$. If its pair has smaller product, its smaller member must be the overall minimum. Otherwise the product would increase, by monotonicity of $x(S-x)$ up to $S/2$ at the larger sum $S$. Its larger member is consequently the maximum. Write the outer and inner pairs as
$$
 E=(a,a+r+s+h),\qquad I=(a+r,a+s),\qquad 0<r<s.
$$
Their differences, outer minus inner, are $h$ and $ah-rs$. Thus reversal occurs exactly for $ah<rs$. Adding $j$ to all four entries changes the second difference by $jh$, with no change in the first. The tie is at $a+j=rs/h$ and need not be integral.

[The earlier Catalan calculation](../hyperelliptic_kernel_catalan_20261129/ADDITIVE.md) identifies the unique prime quartet with opposite unit gaps. Indeed $h=1$ and $rs=a+1$, and opposite parity of the sums requires the minimum prime to be 2. Hence $(r,s)=(1,3)$. In **every** such unit-gap switch the shift by one gives the rectangle
$$
 \begin{pmatrix}rs&r(s+1)\\(r+1)s&(r+1)(s+1)\end{pmatrix}.
$$
The diagonal products both equal $4T_rT_s$ for $T_i=i(i+1)/2$. In particular,
$$
 3+5=8<9=2+7,\qquad 3\cdot5=15>14=2\cdot7,\qquad
 4\cdot6=3\cdot8=24.
$$
The first two sums are the consecutive powers in [Mihăilescu's theorem](https://doi.org/10.1515/crll.2004.048). Only the numerical identity is needed here.

## The all-translate rank theorem

Let $t\ge2$ be an integer. Order the entries as
$$
 (A,B,C,D)=(t,t+1,t+3,t+5).
$$
The outer pair is $(A,D)$. We have $A+D-B-C=1$ and $AD-BC=t-3$. The sum order is fixed, the product order reverses at 2, ties at 3 and agrees from 4 on.

Write $\ell=(\log A,\log B,\log C,\log D)$ with real logarithms. Let $R$ be the rank of the four integer prime-exponent vectors, equivalently the rational rank of $\ell$. The table gives bases over $\mathbb Q$ of the spaces of relations. The last column is the rank after passing to the three log differences $\log(B/A),\log(C/B),\log(D/C)$.

| $t$ | Labels | $R$ | Complete independent product relations | Difference rank |
|---:|---|---:|---|---:|
| 3 | 3, 4, 6, 8 | 2 | $AD=BC$, $B^3=D^2$ | 2 |
| 5 | 5, 6, 8, 10 | 3 | $A^3 C=D^3$ | 3 |
| 15 | 15, 16, 18, 20 | 3 | $A^8 B^5=C^4D^8$ | 3 |
| All other $t\ge2$ | | 4 | None | 3 |

**Proof.** Clear denominators in a rational relation to get integer exponents with product 1. A prime supported at only one participating entry forces that entry out.

For even $t$ only $A$ is even. After removing it the three odd entries are pairwise coprime, because their differences are 2 or 4. This gives rank four.

Suppose $t$ odd. The even entries $B,C,D$ have pairwise disjoint odd prime supports. A nontrivial relation omitting $A$ would require two powers of two among them. They are at least 4 and are at distance at most 4, so the only possibility is 4 and 8, forcing $t=3$.

In a relation using $A$, the possible prime divisors of $A$ divide $1,3,5$, by subtracting $A$ from the other entries. Thus $A=3^e5^f$. For each positive exponent the corresponding entry $C$ or $D$ must participate with sign opposite to the exponent of $A$. Its odd part must be a power of the corresponding prime. To balance the valuation at 2, at least one additional even entry must be a pure power of 2.

* If $A=3^e$ with $e>1$, then $C=3(3^{e-1}+1)$ forces the parenthesis to be a power of two. For a positive even exponent it is 2 modulo 8 and greater than 2. For an odd exponent it is 4 modulo 8 and must equal 4. This leaves only $A=9$, but $B=10,D=14$ supply no pure power of two.
* If $A=5^f$ with $f>1$, then $D=5(5^{f-1}+1)$ would require a power of two greater than 2 congruent to 2 modulo 4.
* If both exponents are positive, then $B=2^k$ and $15\mid 2^k-1$, so $4\mid k$. Now $C=2(2^{k-1}+1)$ forces $2^{k-1}+1=3^b$. Modulo 8, $b$ is even. The two factors $3^{b/2}\pm1$ of $2^{k-1}$ are powers of two differing by 2, hence 2 and 4. Thus $k=4$ and $A=15$. The original $8+1=9$ has returned **inside the proof**, as $B/2+1=C/2$.

The remaining single-prime cases are $A=3,5$. Direct multiplication gives the table's relations. At 3 take independent entries 3 and 4, at 5 take 5, 6 and 8, and at 15 take 15, 16 and 18. This proves the ranks. For the last column, coefficients of linear combinations of differences are precisely the vectors with coordinate sum zero. Only the relation $AD=BC$ in the displayed bases has that sum, and the other relation at 3 has sum one. This proves the last column. In particular a shared scale is necessary to see both of the rank-three exceptions.

## The Moore test is exactly the same divisor test

For odd integers $t>1$ put $d=(t^2+3)/4$. The nonprincipal eigenvalues in the diameter-two Moore calculation are $(-1\pm t)/2$. Indeed $A_G^2+A_G=(d-1)I+J$ for the adjacency matrix $A_G$, by the unique paths of length at most two. From the order $1+d^2$ and zero trace the multiplicities must satisfy
$$
 f+g=d^2,\qquad t(f-g)=d(d-2).
$$
Thus integrality requires $t\mid15$, since $16d(d-2)=t^4-2t^2-15$. Conversely, if $t\mid15$, the difference is integral, has the same parity as $d^2$, and is smaller in magnitude. The multiplicities are positive integers. See [Hoffman–Singleton](https://www.mathpuzzle.com/MAA/29-HoffmanSingleton/Venn%20Diagrams/ibmrd0405H.pdf) and [the repo's degree test](../moore_degree_condensation_fermat_voltage_20261206/README.md).

There is a direct arithmetic common denominator. The other three entries have product $BCD\equiv15\bmod t$. A dependence involving $A$ first forces the **radical** of $t$ to divide 15. The even-entry argument above excludes repeated prime factors. Hence
$$
 R<4\quad\Longleftrightarrow\quad t\mid BCD
 \quad\Longleftrightarrow\quad t\mid15
 \quad\Longleftrightarrow\quad\text{the two Moore multiplicities are integral}.
$$
The first three tests also make sense for even $t\ge2$, when all three fail. The degrees at $t=3,5,15$ are $3,7,57$. This is an equivalence of arithmetic tests. It constructs no degree-57 graph. The pentagon $d=2$ has irrational gap $\sqrt5$ and lies outside the integer parameterization.

## Exact use of Schanuel

**CITED.** For any finite list of positive algebraic numbers, rationally independent real logarithms are algebraically independent over $\overline{\mathbb Q}$. This follows from [OpenAI's complex Schanuel manuscript](https://github.com/openai/math/tree/0a7d702ba75db81ba09de7600adeefcd637588c1/preprints/Schanuels-conjecture-December-11-2026) since the exponentials are algebraic. It is also the direct [ComplexLogarithms challenge statement](https://github.com/openai/math/blob/0a7d702ba75db81ba09de7600adeefcd637588c1/lean/ComparatorChallenges/ComplexLogarithms.lean). The challenge file specifies the target. [Andrew Sutherland's December 19 report](https://math.mit.edu/~drew/schanuel/) documents independent checks of the solutions for that revision, including the two named challenges. It records a separate whole-build replay that ran out of memory and an alternative replay that passed. This updates the evidence available at [the repo's December 12 intake](../../../research/schanuel-release-audit-and-prime-log-tournament-kernel.md). We did not run those checks locally or independently referee the manuscript.

**Consequence.** The two rank columns above are exactly the corresponding transcendence degrees. Every polynomial relation among the four logarithms over $\overline{\mathbb Q}$ belongs to the ideal generated by the linearized relations in its row. Indeed choose a rational linear basis from the logs, eliminate the others, and use algebraic independence of the remaining coordinates. Conversely the generators vanish by the written product identities. For instance the whole ideal at 15 is generated by $8X_A+5X_B-4X_C-8X_D$. No transcendence result is needed to locate the ranks or derive the Moore criterion.
