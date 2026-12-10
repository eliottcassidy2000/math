# Erdős #25: a gap between divisor-carrier price and Haar union mass

2026-12-10. **Status:** proved obstruction to a particular tail-proof strategy. It is not a counterexample to [Erdős #25](https://conjectures.io/problems/erdos25-erdos-25) or to a sharper delayed-count inequality.

The [carrier cut](erdos25_coordinate_carrier_cut_erdos_20261210.md) pays 1/r for an ancestral residue class mod r, with r dividing the arriving modulus. [Bounded-overlap blocks](erdos25_cyclic_private_blocks_erdos_20261210.md) suggested trying to approximate the Haar union mass of every private block by a divisor-carrier cover, up to a universal constant. This fails even for finite blocks of squarefree zero classes. Fractional covering does not restore a constant.

## Construction and dual bound

Choose finitely many distinct primes p_i, put w_i=1/p_i, and let μ=Σ_i w_i tend to infinity while max_i w_i≤μ^(-3). Such pools exist: for each integer M≥4, take successive primes above (M+1)^3 until their reciprocals first sum to at least M. Euler's divergence gives a finite stopping point, with μ∈[M,M+1). Put k=ceil(2μ). The block consists of the rules 0 mod ∏_{i∈S}p_i for **every** k-subset S. The moduli are distinct and none divides another.

For this block a carrier can only be the zero class for the product associated to a subset T of size ≤k; it covers precisely the k-sets containing T. Allow a fractional collection x_T≥0 with Σ_{T⊆S}x_T≥1 on every k-set S. Its price is Σ_T x_T ∏_{i∈T}w_i. Write e_j for the elementary symmetric functions of the vector w, with e_0=1. The **price is at least e_k / max_{0≤j≤k}e_j**: multiply each cover inequality for S by ∏_{i∈S}w_i and sum. The coefficient behind x_T is ∏_{i∈T}w_i times the degree-(k−|T|) elementary symmetric function on the complement of T, at most ∏_{i∈T}w_i·max_j e_j. This is the explicit fractional dual certificate. By e_j≤μ^j/j! and Stirling at the maximum near μ, max_j e_j ≤ C e^μ/√μ.

## Actual Haar mass is smaller

Let Y count divisibility by the selected primes under Haar probability. By CRT it is a sum of independent Bernoulli variables of means w_i; block union mass is P(Y≥k). Set v_i=w_i/(1−w_i). The probability of Y=j is ∏_i(1−w_i)·e_j(v). Also (j+1)e_{j+1}(v) ≤ (Σv_i)e_j(v), by summing over all j-subsets. For j≥k and μ≥4, the ratio is at most 2/3, since Σv_i≤μ/(1−max w_i). Hence

    P(Y≥k) ≤ 3 e^(−μ) e_k(v)
            ≤ 3 e^(−μ) (1−max w_i)^(−k) e_k(w)
            ≤ C' e^(−μ) e_k(w).

The last factor (1−max w_i)^(−k) is bounded, since k≤2μ+1 and max w_i≤μ^(-3). Combining with the dual estimate, the cheapest fractional divisor cover costs at least c√μ times the Haar union mass. This ratio is unbounded.

## Interpretation

The dual is a nonidentically weighted instance of the small-cover problem in [Frankston–Kahn–Narayanan–Park's fractional expectation-threshold framework](https://annals.math.princeton.edu/2021/194-2/p02); no threshold theorem is used. The immediate research transfer comes from keeping the marked multiplicity coefficients rather than a single evaluation, as in the [Paley II doubling coefficient calculation](https://github.com/eliottcassidy2000/math/blob/aea0cf4af4c545610918e20b0c84dd48388898cc/05-knowledge/results/wang_hadamard_permanent_orbit_compression_20261210/DOUBLING-COEFFICIENTS.md). Here the e_j coefficients separate the union from the price of covering its minimal witnesses.

This obstruction already uses zero residues, where every finite delayed union of multiples equals its ordinary periodic union on positive integers and has ordinary density. The obstruction is to the **sum of divisor-carrier charges**, not to actual density, not to a possible bound for partial counts, and not to a weighted signed counting argument. A possible next test is whether an unweighted cover can be replaced by exact factorial-moment cancellation on each finite block while keeping uniform control for n below the full CRT period.
