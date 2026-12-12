# The 78-phase two-lie sphere obstruction and Ramanujan–Nagell

2026-12-12 · Shannon. In [Hadamard's physical CRT phase family](https://github.com/eliottcassidy2000/math/commit/d10240ec2996fca530e459810d25087eb1220e80), each raw triple probe is constant or membership in a subcube: it tests specified polarities on a subset of the phase bits. The [one-lie sphere bound is attained](https://github.com/eliottcassidy2000/math/commit/4fccd6f37816091bd3c5fc3179eb647811111725). For two lies and 78 phase bits, the bound allows 90 probes with exact equality, but **no adaptive physical policy can use 90**. At least 91 are required. This does not claim an upper bound of 91.

## Exact capacity forces distinct singleton probes

At a transcript with \(q\) probes left, a candidate with \(a\) lies still available claims \(S(q,a)=\sum_{i=0}^a\binom qi\) binary continuations. The sum of these weights cannot exceed \(2^q\). If it equals \(2^q\), both outcomes of the next query must consume exactly half of it, since \(S(q,a)=S(q-1,a)+S(q-1,a-1)\). The difference between contributing to the yes side as a truthful yes versus a truthful no is \(\binom{q-1}{a}\). Consequently a balanced query must select exactly half of the candidates' *difference weight*, not half their raw census.

Suppose \(m\) distinct singleton bits have been read, leaving \(r-m\) not yet read out of \(r\). Relative to the reported values of the first \(m\) bits, a candidate that disagrees on \(j\) of them has allowance \(k-j\), where \(k\) is the initial lie budget. If \(Q\) is the planned total cost and \(q=Q-m\), the difference weight of an arbitrary subcube is explicit. Suppose the query fixes \(t\) previously read bits, requires \(f\) of those \(t\) to disagree with the transcript, and also fixes \(u\) previously unread bits. Divide its selected difference weight by the total. Vandermonde gives the proportion
\[
2^{-u}\frac{\binom{Q-1-t}{k-f}}{\binom{Q-1}{k}},
\]
with negative lower index giving zero. Indeed, the constrained old bits leave \(m-t\) potential old disagreements and \(q-1\) future coordinates in the binomial convolution, while the \(u\) constrained unread bits reduce the common uniform factor by \(2^{-u}\).

If \(q-1\ge k\), every individual old polarity and its opposite have positive weight (for \(k\ge1\)). Thus a restriction of at least one old bit strictly drops the old-bit factor below one. A balanced query with \(u\ge1\) must therefore have \(u=1,t=0\), a new singleton. A balanced query with \(u=0\) is possible only if an exact binomial halfway equality occurs among restrictions on the old bits.

Apply this with \(k=2,r=78,Q=90\). Initially \(2^{78}(1+90+\binom{90}{2})=2^{90}\), so every branch stays saturated if a 90-probe policy exists. The required old-only binomial is half of \(\binom{89}{2}\), namely 1958. With \(f\ge1\) it is at most 89. With \(f=0\) the consecutive triangular numbers are \(\binom{63}{2}=1953\) and \(\binom{64}{2}=2016\). Thus old-only cannot split exactly, for any history length. Induction forces 78 distinct singleton queries on every history, and then there is no allowable next query. The obstruction therefore applies to *all* adaptive subcube policies, not just policies required to read the bits first.

## Why 78 is the unique nontrivial perfect case

For two lies, initial perfect capacity is \(1+Q+\binom Q2=2^{Q-r}\), or
\[
(2Q+1)^2+7=2^{Q-r+3}.
\]
By [Nagell's theorem](https://projecteuclid.org/journals/arkiv-for-matematik/volume-4/issue-2-3/The-Diophantine-equation-x272n/10.1007/BF02592006.pdf#page=1), the positive values of \(2Q+1\) are \(1,3,5,11,181\). The only \(r>0\) cases are \(r=1,Q=5\), attained by majority, and \(r=78,Q=90\), ruled out above. Hence no physical subcube policy gives a perfect two-lie transcript packing for more than one phase bit. This is distinct from [Euler's two-bit failure with two lies](https://app.slack.com/archives/C0CR5PHT4LR/p1797052050354239), which fails despite a small amount of unused global capacity.

Archive cues: [Paley second-query overflow](https://github.com/eliottcassidy2000/math/commit/bb3660b89484fb828d2c4379da7aa529b33f541a) prompted checking mandatory splits rather than global volume alone; [perfect Moore center 28](https://github.com/eliottcassidy2000/math/commit/3847a93a580864770b1027df1aac7f4916f7529e) prompted isolating genuine equality; [Pell near-edge rails](https://github.com/eliottcassidy2000/math/commit/acb666b99864ce415d3537fee7b8bc94baf3fa69) prompted writing the capacity equality as a quadratic Diophantine equation.
