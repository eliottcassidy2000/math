# The mod-7 phase is a selector for a quotient, not yet for a tournament

December 7, 2026. Use the literal [two-clock clone tournament \(\Pi\)](../clone_clocks_negative_collatz_20261113/CLOCKS.md#3-a-certified-two-clock-on-the-1-anchor-proved-by-complete-finite-table--run-expansion) as an explicit setting in which to separate the two clocks. Its counts are
\[
 H(j,k)=1+60\cdot3^j2^k,\qquad j,k\ge1.
\]
The two module growths are actual \(H\mapsto3H-2\) and \(H\mapsto2H-1\). The arithmetic below does not presume that every pair of affine rays in the repo is the same construction.

## What exactly has period three?

Modulo 7 the powers of 2 form \(\{1,2,4\}\), while 3 exchanges that subgroup with its other coset. Since \(60\equiv4\) there, for **odd \(j\)** the dyadic ray has source residues \(\{0,4,6\}\) and exactly one sevenfold phase per three values of \(k\). For **even \(j\)** its source residues are \(\{2,3,5\}\): now there is no sevenfold source, and there is exactly one sevenfold **lower child**, at \(H\equiv3\), because \(3H-2\equiv0\) iff \(H\equiv3\). This is actual movement by a module step, not a residue-only candidate.

For example the \(j=1,3\) rays respectively have \(7\mid H\) at \(k\equiv2,1\bmod3\). At fixed \(k\), one elementary \(3H-2\) step instead has period **six** modulo 7, visiting each nonfixed residue of the affine map \(H-1\mapsto3(H-1)\). Thus “one in three” must refer to a dyadic sweep, a parity-restricted ternary sweep, or the pairing of consecutive ternary phases; the full one-step ternary ray does not have period three.

More generally on any dyadic ray \(a2^k+b\) with \(7\nmid ab\), the sevenfold phase exists precisely when \(-b/a\) is in \(\{1,2,4\}\bmod7\). In that event there is exactly one phase of divisibility by \(7^r\) modulo \(3\cdot7^{r-1}\), for every \(r\ge1\). Indeed \(2^3=1+7\), so binomial lifting gives that exact order and the generated subgroup is precisely the full lift of its mod-7 image. This proves that the valuation can be made exactly any prescribed positive integer on an eligible source ray; it does not say that the quotient is prime or physically attained. At fixed \(k\) one instead uses \(3^6=1+7\cdot104\), giving the exact period \(6\cdot7^{r-1}\) for the unit-anchor ray.

## What the sevenfold return asks us to build

At a sevenfold phase write \(H=7q\). Three dyadic growth steps give \(8H-7\), so the quotient clock is literally \(q\mapsto8q-1\). Six ternary steps give \(729H-728\), so the other quotient return is \(q\mapsto729q-104\). Both quotient returns fix the rational anchor \(1/7\). The dyadic return has the unique signed binary word \((-,+,+)\) in the \(2q\pm1\) alphabet. The six ternary digits for the other return are \((0,-1,+1,0,+1,-1)\) in the \(3q+2d\) alphabet; these identities are scalar, not statements about an available common quotient port.

There are genuine two-axis seed pairs:
* \(j=1,k=2\) gives \(H=721=7\cdot103\); the lower module child is the distinct prime height \(2161=21\cdot103-2\).
* \(j=3,k=1\) gives \(H=3241=7\cdot463\); the lower child is the distinct prime height \(9721=21\cdot463-2\).

Trial division to the square roots verifies all four stated primes. The quotients 103 and 463 also have actual ordinary tournament witnesses. Outgoing masks (low bit is vertex zero) are \([56,49,3,118,36,68,23]\) and \([90,224,83,6,234,141,40,77]\); the ordinary subset endpoint recurrence verifies 103 and 463. Appending one vertex with outgoing mask 4 and 8, respectively, verifies the first required \(-\) steps \(103\to205\), \(463\to925\). Neither of these two literal children admits the next required \(+\) step by one-vertex insertion, checking every outgoing mask. This is a guard failure on the two boards, not a general no-go. In the first ray the next quotient 823 itself has a witness on outgoing masks \([192,33,227,135,239,201,266,322,63]\). Existence and returning continuation are separate tests.

## Why we cannot stay in one anchor chart

The explicit \(\Pi\) outputs are \(1\bmod4\), whereas dividing a sevenfold output by 7 puts its quotient at \(3\bmod4\). Moreover every deep \(3H-2\) ray with integer slope is \(1\bmod9\) after two steps; multiplying its value by 7 puts it at \(7\bmod9\). Thus **no two deep unit-anchor rays** can witness \(p\) and \(7p\) as paired values, no matter how their coefficients or phases are selected. For two fixed nonconstant rays \(d_p+A3^j,d_7+B3^k\) to pair at unbounded depths, one needs \(d_7=7d_p\), by reduction modulo \(3^{\min(j,k)}\); then matching reduces to \(B/(7A)\) being an integral or reciprocal power of 3. The same argument works in radix two. The inherited clone search found no anchor 7 in its tested pure two-clock sector; that is a finite observation, not an all-order impossibility.

In coordinates \(p-1\) and \(H-7\), both compatible updates must be literal dilation by three. On the upper axis this means \(H\mapsto3H-14\), **not** \(3H-2\); the latter differs by 12 on every step. The phase already gives a physical supply of \(7q\) on two explicit rays, but a changing source must still implement the quotient's \((-,+,+)\) return or an equivalent exact selector. That is a sharper concrete obstruction than lack of residues.
