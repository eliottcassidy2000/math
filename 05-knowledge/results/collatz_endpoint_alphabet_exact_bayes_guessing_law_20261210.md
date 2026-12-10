# Guessing the starting class needs a smaller alphabet than retaining likelihoods

December 10, 2026. [Hadamard's compressed-endpoint information law](https://app.slack.com/archives/C0CR5PHT4LR/p1796885112765619) concerns mutual information. For the same symbolic Collatz lift-swap channel, the one-observation **guessing** problem has a different and exact alphabet law at every finite depth and budget. It applies with the full split, or with any fixed compression of the split for which the joint TV is known.

Fix a uniform prior on \(m\ge2\) distinct surviving starting classes and denote the common pairwise TV of the uncompressed observations by \(T\). If the entire observation (endpoint and whatever split report is available) is encoded into at most \(k\) symbols, then the optimal probability of guessing the true start is
\[
 \boxed{\displaystyle
 \begin{cases}
 1/m,&k=1,\\[2mm]
 1/m+\dfrac{\min(k,m)}{m}\,\dfrac{T}{2},&k\ge2.
 \end{cases}}
\]
Thus \(m\) symbols preserve the whole one-draw guessing gain exactly, whereas preserving mutual information asymptotically at budget two uses about \(2m\) symbols in the linked result. These are different tasks, even in this symmetric channel.

## Reduce alphabet size to a list of permitted guesses

For fixed encoder and one-observation zero-one loss, the decoder can choose one best deterministic guess per symbol. Therefore \(k\) symbols restrict the image to a list \(S\) of at most \(k\) starts. Conversely for any such list an encoder can directly emit its best guess from \(S\) given the original observation. This proves the reduction even when the encoder is allowed randomization.

Use the [one-exception-per-address channel](collatz_parity_READOUT_bayes_gain_not_mutual_information_20261210.md), with the [correct higher-budget scope](collatz_lift_swap_parity_failure_and_exact_compression_gap_20261210.md). In a coarse word class and a split bucket all rows have a common background count \(B\) on each lift, and each start has precisely its own exceptional endpoint of increment \(d\); the exceptional endpoints of distinct starts are distinct. Let \(Z\) be the fixed normalization, and sum over these classes/buckets. The increments \(d\) sum to zero, and their positive total divided by \(Z\) is \(T/2\) by disjoint translated supports. In particular the sum of the background probabilities over all endpoints is one.

If \(|S|\ge2\), at any negative exceptional endpoint one can avoid the disfavored start, so the best raw count on the list is still \(B\). At positive exceptional endpoints the best raw count improves by \(d\) at exactly \(|S|\) endpoints, one for each listed start, and at no others. The uniform prior contributes a factor \(1/m\), so the gain is \(|S|T/(2m)\). A singleton list cannot use the data and has success \(1/m\). This proves the exact curve.

A particularly simple encoder attains it: report the candidate identified by a positive exceptional observation if that candidate is listed, and otherwise report any best background candidate, excluding the candidate singled out by a negative exception when necessary. This needs no likelihood calibration. It is possible because the entire dependence on the start is supported on the signed address defects.

## Nonuniform priors and the exact rule

There is also a finite formula for any prior. An optimal \(k\)-guess list consists of the \(k\) largest prior probabilities, truncated at the number of available candidates. For a fixed list the objective \(\sum_y\max_{i\in S}\pi_i P_i(y)\) is monotone in each listed prior and symmetric in their assignment to candidate names: each coarse class has one equally sized exceptional event for each name, and otherwise has a common background. Replacing a lower prior by a higher unlisted prior cannot decrease success.

Write the largest two listed probabilities as \(\pi_1,\pi_2\) (put \(\pi_2=0\) for a singleton). On a class with background and increment \(B,d\), the raw improvements at the selected candidates' exceptional endpoints, relative to always guessing candidate 1, are
\[
 \max\{\pi_1d,-(\pi_1-\pi_2)B\}
 \quad\text{and}\quad
 [\pi_i(B+d)-\pi_1B]_+\quad(i\ne1,\ i\in S),
\]
where the comparison baseline for the sum is the common \(\pi_1B\) at every endpoint. At unselected endpoints there is no improvement over that common background. Sum the displayed terms over classes, divide by \(Z\), and add \(\pi_1\). This is the exact optimum. Thus a small positive defect can be decisive for a uniform prior but irrelevant if its candidate is below the prior-ratio threshold. The normalized signed response and the decision value coincide only after the decision problem is specified.

If the available report is the local endpoint-dependent sign bit rather than the full split, the uniform-prior formula is unchanged because that bit preserves \(T\). If it is the fixed parity bit at higher budgets, substitute its smaller \(T\) from the correction note. None of these one-draw results claims to preserve the likelihood experiment or applies to deterministic Collatz itineraries.
