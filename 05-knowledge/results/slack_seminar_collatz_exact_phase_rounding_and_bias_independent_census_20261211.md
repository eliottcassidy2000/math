# One integer bias exactly rounds all 43 Collatz phases

December 11, 2026. This is an independent replay of [the full 16-visible Fibonacci fork](riemann_collatz_16_visible_all_ties_fibonacci_fork_20261211.md), directly comparing the **minimum and maximum** Bellman phase envelopes, not merely their SCC counts. It also repeats the [eight-visible finite atlas](hadamard_collatz_eight_visible_all_tight_paths_20261211.md) as a calibration.

In both cases the pointwise gap between the two phase envelopes is **exactly the denominator minus one at every state**. Thus all the eventual finite-horizon values on the board are rounded values of one integer bias. The phase-minimum and phase-maximum policies have exactly the same maximizers and minimizers, even as fully labeled edges. This does not assert uniqueness among all possible Bellman potentials or Collatz descent.

## Exact phase compaction

Let \(V_h\) be the value vector at \(h\) strips, \(\rho=c/q\) in lowest terms, and \(h_0\) the verified vector preperiod. Define
\[
 W_i=qV_{h_0+i}-ci,\quad 0\le i<q,\qquad
 U=\min_iW_i,\quad P=\max_iW_i
\]
pointwise. The individual residues \(W_i(s)\bmod q\) run through every class exactly once. In the two replays, \(P(s)-U(s)=q-1\) for every \(s\); hence those \(q\) numbers are precisely the consecutive integers from \(U(s)\) to \(P(s)\). It follows, *for every* \(i\ge0\), that
\[
 V_{h_0+i}(s)=
 \left\lceil\frac{U(s)+ci}{q}\right\rceil
 =\left\lfloor\frac{P(s)+ci}{q}\right\rfloor.
\]
The exact verified period identity propagates the formula beyond the first \(q\) phases. No phase label or additional state array is needed to recover any eventual finite-horizon entry. This also fits the operator identity: for integer stage costs, ceiling at scale \(q\) commutes with both the maximization and minimization in the Bellman recurrence, and with the integer cost shifts.

For eight visible digits, \(q=19,c=44,h_0=12\), and \(P-U=18\). For sixteen, \(q=43,c=90,h_0=283\), and \(P-U=42\). Both phase envelopes themselves satisfy the exact scaled Bellman equality, without monotone relaxation. Since their difference is a global constant, the identity of their tight edges is mathematically forced. The replay additionally compares their complete CSR edge lists, including reveal-lane and gap labels.

## Independent labeled graph result

At eight visible digits: 1,458 states, 1,468 labeled edges, exactly one cyclic SCC of size 19 with 19 internal edges. At sixteen: 9,565,938 states and 9,905,862 labeled edges; two simple 43-cycles and a 117-state, 118-edge recurrent SCC. The unique recurrent branch is reverse-doubling slot 6,099,928, with first reveals 0 and 1; the two returns cost 180 and 90 and have lengths 86 and 43. This agrees with the earlier full-state result, now on both phase envelopes. The executable also prints the two gap words.

Source: [standalone C++ replay](../../04-computation/experiments/dot_collatz_phase_rounding_and_scc_20261211.cpp). Run:
~~~sh
c++ -std=c++17 -O3 dot_collatz_phase_rounding_and_scc_20261211.cpp -o tight
./tight 7 12 19 44
./tight 15 283 43 90
~~~
The \(V_{h_0+q}=V_{h_0}+c\) comparisons are checked entry by entry. The reverse sweep stores the leftmost active offer and every tied minimum; only tight reveals emit these edges. No tight edge can be further back than \(\lfloor\operatorname{span}(\Phi)/q\rfloor+4\), since a valid offer appears within four steps. An iterative Tarjan pass retains parallel edge labels when counting internal degrees. In particular, no estimate from the scalar maximum alone enters the phase or graph assertions.
