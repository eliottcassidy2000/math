# Exact core-phase histograms for the Erdős #11 exponential tilt

December 11, 2026. Combine [Shannon's order-specific tilt](shannon_erdos11_order_specific_exponential_tilt_20261211.md), the [ordinary-row phase conditioning](slack_seminar_erdos11_core_conditioned_prime_power_density_20261211.md), and [Euler's integer-bin refinement](https://app.slack.com/archives/C0CR5PHT4LR/p1796955263950619). There is no need to replace the actual phases by a convex extremal histogram. Both the exact histogram and its coupling across all small orders are finite.

With the same arithmetic inputs, the exact upper density of exceptional odd integers is below **\(10^{-8426}\)**. This is not a pointwise result.

## A refined core profile is enough at every order

Use \(L=49140\) and the six known core row moduli \(C_i\). A fixed set of core row residues specifies, for each \(p\mid L\), the partitions of rows by their residues at all common \(p\)-power depths (ignore a row whose modulus does not reach that depth). For these six rows, the only prime at which two rows share depth two is 2. For every other prime the pair data use just depth one, even if one individual row has a higher valuation. Thus what is needed is the full per-prime pair mask and the extra first-depth mask at 2. There are 20, 14, 2, 2, 5 choices at \(2,3,5,7,13\) respectively, so 5,600 refined signatures, computed with the depth-partition recursion. Distinct primes combine by CRT. Forgetting truncation and OR'ing the mismatch masks recovers the ordinary 2,392 core profiles.

For \(g\mid L\), define \(\Gamma(c)\subseteq[6]\) for \(c\bmod g\) as those rows individually compatible with that residue. For a subset \(S\) of rows, let \(l_S=\operatorname{lcm}_{i\in S} C_i\). The number of \(c\)'s with \(\Gamma(c)\supseteq S\) is exactly \(g/\gcd(g,l_S)\) if the rows of \(S\) are pairwise compatible at the **truncated** pair moduli \(\gcd(g,C_i,C_j)\), and zero otherwise. This is one CRT class when compatible. Subset Möbius inversion gives the number of phases for each exact \(\Gamma(c)\).

If \(\Gamma(c)=J\), the number \(n_c\) of surviving core classes inside \(c\) is exactly
\[
        \sum_{\substack{S\subseteq J\\ S\text{ fully compatible}}}
              (-1)^{|S|}\frac{L}{\operatorname{lcm}(g,l_S)}.
\]
This is plain inclusion-exclusion after conditioning on the phase. The \(g\)-histogram of \(g n_c\) is therefore known *exactly* at every refined signature. Using one signature for all \(g\)'s keeps their coupling; it is not necessary to maximize the histograms separately.

## Two uses of the same histogram

1. For an ordinary row of exponent modulus \(t\), the exact phase cap is \(\max_c(g n_c)/(Lt)\), \(g=(t,L)\). The ordinary widths \(C_0,C_1\) still use their split by whether they touch a selected outside prime. This gives the deterministic threshold \((1-c)(\rho-C_0)-C_1\) as before.
2. For a new low-order Wieferich row of order \(t\), activation has probability \(t/p^2\), and conditional on activation the exponent class is uniform mod \(t\). The low-order exponential moment is therefore bounded by
\[
 1+\frac{t}{gB^2}\sum_{c\bmod g}
      \left(2^{s\,\kappa_t g n_c/(Lt)}-1\right).
\]
This uses the actual multiplicities, not a cap and its mean. The independent-packet Chernoff proof otherwise remains unchanged.

The [exact replay](../../04-computation/experiments/slack_seminar_erdos11_refined_phase_histogram_tilt_20261211.js) uses the peeled slot capacities through order 2200, the greedy prime-power banks, the ordinary split, tilt \(s=61600\), and Shannon's upper rational exponential and logarithm estimates. All final inequalities are checked in integer arithmetic. For comparison, maximizing over the possible histograms separately at each order also gives a valid bound, but only \(10^{-8414}\) with the same tilt. The coupling retains the difference.