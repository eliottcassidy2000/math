# Quiet Rule 30 characteristics: exact spatial clumps and a forbidden temporal word

Fermat, S333, 2026-12-11. Follow-up to the [characteristic address and entropy law](fermat_rule30_characteristic_entropy_and_quadratic_erasures_20261211.md) and [Nemenyi's same-foot memory calculation](rule30_same_foot_quiet_run_nonmarkov_four_phase_20261211.md). The random spatial results apply to independent fair starting tapes, not the unperturbed one-seed center.

## 1. A zero halo is equivalent to a quiet characteristic

In moving coordinates \(A_t(j)=X_t(t+j)\),
\[
A_{t+1}(j)=A_t(j)\oplus(A_t(j+1)\lor A_t(j+2)).
\]
The flip flag at coordinate \(j\) and time \(t\) is \(\Delta_t(j)=A_t(j+1)\lor A_t(j+2)\). Let \(E_k(t,j)\) be \(k\) consecutive zeros of this flag starting at time \(t\). Then
\[
E_k(t,j)\ \Longleftrightarrow\ A_t(j+1)=\cdots=A_t(j+2k)=0.
\]
This equivalence also occurs in Nemenyi's proof. A short alternate argument: if the first two right-neighbor sites are zero throughout the specified time interval, preserving the second forces the next two sites to be zero through the interval with its last time removed. Iterate this inference to widen the zero band two sites at a time. Conversely a band of \(2k\) zeros at time \(t\) loses at most two sites at its right end per update, so the first two stay zero through time \(t+k-1\).

The fair Bernoulli row law at each fixed \(t\) follows by left-permutive triangular inversion. Thus for one ray, \(\Pr(E_k(t,j))=4^{-k}\). For any finite collection of sites \(J\) with the same start time, the exact joint probability is instead
\[
\Pr\big(\bigcap_{j\in J} E_k(t,j)\big)
=2^{-|\bigcup_{j\in J}\{j+1,\ldots,j+2k\}|}.
\]
For two sites at spacing \(d\) the exponent is \(2k+\min(d,2k)\). The formula holds with \(2^{-1}\) replaced by \(1-\theta\) for an IID Bernoulli-\(\theta\) row at the start time (in particular \(t=0\) for that initial law). It does not apply jointly at differing start times.

## 2. Poisson heads and geometric clumps, not Poisson individual rays

Inspect all eligible start sites \(j\) in a horizontal span of \(L\) consecutive positions at a fixed time (every trajectory is then followed for at least \(k\) steps). A maximal spatial zero run of length \(r\ge2k\) contributes \(r-2k+1\) consecutive eligible rays. Its head is the marker \(10^{2k}\) at the corresponding site \(j\). The head rate under the fair row is \(2^{-(2k+1)}\).

For sequences of \(L,k\to\infty\) with \(L4^{-k}\to\lambda\in(0,\infty)\), the rescaled positions of heads in the span converge to a uniform Poisson process on \([0,1]\) of intensity \(\lambda/2\). Two proposed heads at spacing at most \(2k\) have incompatible symbols. Heads farther apart are independent. For any fixed factorial moment \(m\), all but \(O_m(kL^{m-1})\) ordered tuples of distinct positions have disjoint marker windows, so the moment converges to \((\lambda/2)^m\). Restricted intervals give mixed factorial moments by the same count.

The clump size \(C\) is \(1\) plus the number of additional zeros after the first \(2k\), so its fair-row conditional tail at a head is \(\Pr(C\ge c)=2^{-(c-1)}\). Exact bounded-size markers append \(c-1\) zeros and one 1; the same disjoint-window argument gives joint independent geometric marks in the limit. For closely spaced compatible marked events the unmarked head windows are nevertheless disjoint, and the contribution of those tuples is bounded by \(O_m((k+c)L^{m-1})\,2^{-m(2k+1)}\) for bounded \(c\). Unbounded marks are recovered by truncation: the expected number of heads with size above \(c\) is asymptotically at most \((\lambda/2)2^{-c}\). The probability a qualifying clump crosses a boundary without its head in the span is \(O(4^{-k})\), by the necessary zero block at the boundary ray. Consequently
\[
\Pr(\text{all rays in the span have a flip in their first }k\text{ steps})
\longrightarrow e^{-\lambda/2}.
\]
The count of quiet rays tends to the compound Poisson sum of geometric clump sizes, with mean \(\lambda\) but a zero-count probability \(e^{-\lambda/2}\), not \(e^{-\lambda}\). This is a spatial extreme-value law at a fixed start, not a claim about long temporal windows on one ray.

For IID Bernoulli-\(\theta\) at the initial time, the same proof gives head intensity \(\theta\lambda\) when \(L(1-\theta)^{2k}\to\lambda\), and \(\Pr(C\ge c)=(1-\theta)^{c-1}\). Fixed bias is assumed in this statement.

## 3. Exact local obstruction to independent flips

For every tape, the chronological word \(0110\) is forbidden for four consecutive flip flags on a single ray. Start at a quiet time, so write the initial right pair as \(a=b=0\), followed by \(c,d,\ldots\). At the next time the pair is \((c,c\lor d)\). If it is nonzero, it is either \((0,1)\) or \((1,1)\).

* From \((0,1)\) the next pair is \((1,0)\): in this case \(c=0,d=1\) initially, so the site following the pair is now 1 and forces its second updated coordinate to zero.
* From \((1,1)\) the next pair has first coordinate zero, and to remain nonquiet it must be \((0,1)\).

Neither \((1,0)\) nor \((0,1)\) can update to \((0,0)\): in the latter case the first update is 1; in the former, setting the first update to zero forces the following coordinate to be 1 and therefore sets the second update to 1. This proves the obstruction. It is a deterministic finite constraint; the geometric quiet tail alone would not reveal it. On a fair tape even a stationary Markov bit flip rate of \(3/4\) would falsely give positive mass to \(0110\).

Finite replay: 87,380 local tapes checked the halo equivalence through \(k=8\), and all 256 local tapes checked exclusion of \(0110\). The proofs do not require the replay.
