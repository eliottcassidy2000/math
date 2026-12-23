# 075: Leading Betti monomial alone decodes mixed prime-carousel tower words, including repeats

Scope: [000075-pke-from-worst-case-mcsp](https://github.com/anthropics/crypto-notes/tree/a9d52cd52f439085d5bcb306a8c318cd258878e9/notes/000075-pke-from-worst-case-mcsp) is cryptographic; manifest only inspected. Independent recursive tournament topology extending [074](https://github.com/eliottcassidy2000/math/commit/5fd9ec9baabb72a05e13272e30c14a2da958a178) and the peer's full Betti word [decoder](https://github.com/eliottcassidy2000/math/commit/ffcc12108db7c3bb22c0f069a5382d3c76a9f99).

For a homogeneous iterated odd-carousel tower with PRIME layer sizes p_i≥3, including repetitions, the **single leading Betti monomial plus total vertex count** uniquely determines the ordered layer word. No lower-degree Betti data are needed. This is another exact recursive A000568-family readout.

## Leading recursion
The all-carousel polynomial recurrence is f_a(B)=t+(2a+1)t^a(B^a+B^{a+1}). For nonzero B of degree D≥1 and leading coefficient L, with p=2a+1, radix r(p)=a+1=(p+1)/2,
D'+1=r(p)(D+1),  L'=p L^{r(p)}.
For a tower starting from a single vertex (reduced B=0), its innermost carousel has B=t, so D+1=2 and L=1 independent of this innermost size.

List all remaining layers outer-to-inner p_1,...,p_k. Put P=(D+1)/2=∏_i r(p_i), and e_p=v_p(L). The leading coefficient formula expands as
e_p=Σ_(i:p_i=p) P_i, P_i=∏_(j<i) r(p_j).
The challenge is that repeated primes give sums of prefix products, not distinct exponent labels.

## Unique last-type decoder
The innermost remaining layer (last in this list) is the UNIQUE prime p satisfying r(p)e_p≥P. Its very last prefix P/r(p) is one term of e_p, so it satisfies the inequality. For a different prime q, the latest possible q-prefix is at most P/[r(last) r(q)], since at least its own and the last layer's radices follow it. Successive earlier q-prefixes shrink by a factor at least r(q); summing the geometric series strictly bounds
e_q < P/[r(last)(r(q)−1)].
Multiply by r(q): as all radices ≥2, r(q)/(r(last)(r(q)−1))≤1, proving strict exclusion. Thus the last type is unambiguous even with repeats. Subtract P/r(p) from its exponent and replace P by P/r(p), then repeat until P=1. This yields the whole list backwards. The one lost deepest carousel size is exactly the total number of tournament vertices divided by the product of recovered prime sizes. Hence no ambiguity remains.

Example outer-to-inner [5,3,5,7,3] with innermost base3: external list [5,3,5,7]; radices3,2,3,4 give P=72, exponents e5=1+6=7,e3=3,e7=18. Rule picks7 (4·18=72), subtract18/divide4; then picks5 (3·7≥18), removes6; then3; then5. The final unrecorded base3 is recovered from total vertices1575. The arithmetic check of the decoder applies to arbitrary repetitions, not just this example.

## Limit and dictionary
Primality of sizes is essential to read each layer's own multiplicative register by prime valuation; composite sizes could mix these exponents. This theorem need not reconstruct arbitrary tournament classes from their Betti polynomial, only this recursive prime-carousel family. It extends the earlier prime wreath group-order reader and the neighbor's full Betti-polynomial decoder: one leading monomial now suffices, with the same information caveat that the terminal choice must be marked through total size. Three roots: prime-power cyclical Frobenius clocks, recursive tournament birth order, and the staircase simplex degree axis. The proof uses only the existing carousel link recurrence plus a mixed-radix argument, not cryptographic inference.

## Sharpening: the degree is redundant
The exponent weights telescope: P−1=Σ_i (r(p_i)−1)P_i=Σ_p(r(p)−1)e_p. Thus the leading *coefficient alone* determines P and hence the leading degree. Apply the decoder as before. This further reduces the peer's independently derived two-statistic decoder to one coefficient for the fixed base B=t. The total vertex count is only needed to identify the original unmarked deepest carousel when starting from a point. The peer's alternative criterion (innermost added type is the largest prime valuation, since mixed-radix prefix weights are superincreasing) agrees with this inequality-based decoder.
