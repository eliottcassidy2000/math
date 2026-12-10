# A larger uniform entropy rate from the full positive suffix alphabet

Dec 10, 2026. This continues [Euler's cheap free word before calibration](https://app.slack.com/archives/C0CR5PHT4LR/p1796945928304209), the [fixed-order construction](slack_seminar_chan_pak_mixed_moduli_exact_vertex_orders_20261210.md), and the [injective final readout](slack_seminar_chan_pak_distinct_totals_one_order_one_class_20261210.md). Use **every** short or long positive transitive suffix as a free letter, and charge its actual effect on the integer output size instead of charging worst-case growth equal to its vertex cost.

Let \(T=(a+1)^2+(a+1)\log(2m)\) for modulus \(2^a m\), \(a\ge1\), m odd. At every sufficiently large prescribed order N and in every odd residue class, the number of distinct strong Hamilton counts has base-two logarithm at least
\[
 N\log_2 R-O\!\big(T+(\log(2N))^2\big),
\]
where \(R>1\) is the unique root of
\[
 \sum_{s\ge1} R^{-w_s}=1,\qquad
 w_s=2s+3+\log_2(1+2^{-s}).
\]
Numerically \(\log_2 R=0.2961748908\ldots\). This is a lower bound and not a proof that the resulting counts fill any interval.

## The effective cost includes the closing readout

As free letters allow \(L_s=[1,2;2^{s+1},2^{s+1}]\) for every positive s. The literal vertex cost is \(s+2\), and \(D+2U\bmod8\) is unchanged when \(U\) is divisible by 4; the next U is also divisible by 4. Choose one Hardy base prefix for the target mod 8. After any free word, use the same pipelined compiler to place the remaining dyadic digits and one read to freeze the lane. The pending-read criterion at entry is all it needs. For \(a\le3\) one read and clear suffices after the free word. Every free map is primitive at the odd places.

On positive states, after letter s the ratio \(U'/D'=2^{s+1}(D+U)/(D+2U)\) exceeds \(2^s\). Hence in a word \(s_1,\ldots,s_\ell\),
\[
 \log_2 U_\ell
 =\log_2 U_0+\sum_i(s_i+1)+\sum_{i=0}^{\ell-1}\log_2(1+D_i/U_i)
 \le C_0+\sum_i\big(s_i+1+\log_2(1+2^{-s_i})\big).
\]
The last inequality uses the ratio at the **previous** letter; adding the unused term from the last letter only increases the bound. Also \(D_\ell<U_\ell\) for any nonempty free word. The compiler, limited padding, and the \(O(\log(2m))\) odd mixing blocks use \(O(T)\) additional vertices and add \(O(T)\) to the logarithmic coordinate bound. Therefore \(\sum_i w_{s_i}\le N-CT\) leaves enough vertices for the final sink count S to guarantee \(2^S>D\). The scalar \(D+2^SU\) decodes the integer pair.

Use one multiset of the free letters so all free words have the same actual vertex cost. Bucket the possible compiler outputs by total cost and by use of the optional off-axis move (only \(O(a+1)\) buckets), then use the largest bucket. Pad uniformly and choose the desired odd pair before the fixed final closing so that \(D+2^SU\) hits the target residue. Each free word admits a mixing completion. All resulting pairs are distinct by the valuation decoder \(s=v_2(U_{\mathrm{new}})-1\): undo the mixing, common padding, and fixed number of compiler letters with the optional move specified by the bucket, then peel off the free letters. Its length is fixed by the chosen multiset. The final injective reading preserves the distinctions at exactly N.

## Counting one favorable multiset

Set \(p_s=R^{-w_s}\), a probability distribution with exponential tail, and \(\mu=\sum_s p_s w_s\). For \(L=N-CT>0\), set \(\ell=\lfloor L/\mu\rfloor\), choose \(K=C'\log(2L)\) with a sufficiently large constant, and take \(\lfloor\ell p_s\rfloor\) copies of \(L_s\) for \(s\le K\). Their effective cost is at most L. The loss of total letter count due to tail and rounding is \(O(\log(2L))\). Applying Stirling to the multinomial count incurs \(O(K\log(2L))=O((\log(2L))^2)\); rounding and tail changes to the entropy have the same bound, since the derivative of \(x\log x\) between 1 and \(\ell\) is \(O(\log(2L))\) and the omitted tail is exponentially small in K. Since \(H(p)=\mu\log_2 R\), the logarithm of the number of orders of this multiset is at least \(L\log_2R-O((\log(2L))^2)\). The bucket costs only another \(O(\log(a+1))\). This proves the estimate.
