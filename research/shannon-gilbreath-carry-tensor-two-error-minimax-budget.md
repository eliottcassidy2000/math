# Sharp joint real/congruence error budget for coarse Gilbreath carry reads

Combine [the full generalized weight hierarchy](shannon-gilbreath-carry-tensor-full-generalized-support-hierarchy.md) with the primary [Arithmetic tensor geometry two-error theorem](https://github.com/openai/math/blob/main/preprints/Arithmetic-tensor-geometry-December-11-2026/build/main.tex#L234-L305). The latter separates a highly divisible but possibly large error from a small real Frobenius error in shared-index tensors. Here is a sharp finite **observation-model** analogue adapted to the actual binary-face carry tensor. It does not invoke the planar spectral theorem to prove a prime-height bound.

At dyadic depth 2^k write N=2^k and C=C_k for the injective face-parity tensor on N binary transition bits. We may make t arbitrary independent linear XOR queries of those bits, adaptively chosen; the input is a supplied affine class of possible parity tapes. From the transcript construct a single approximation Z of the full carry-mask tensor Y=C(b), with Z entries in 2^(−B)Z. For each compatible b allow an arbitrary, input-dependent correction G(b)∈2^q Z entrywise, q≥1, and define the real residual L(b)=C(b)−Z−G(b). These are exactly two different error budgets: high valuation and real norm. Neither the sign tape nor the hidden actual prime gap magnitudes are presumed independent.

**Exact minimax theorem.** On the entire parity cube with at most t≤N queries and denominator precision B≥1, the smallest possible worst-case squared Frobenius residual is
```
E_B(t)= d_k(N−t)/4,
d_k(r)=Σ_(i=0)^(r−1)2^(k−popcount(i)).
```
For B=0 we give a universal bracket; the integral worst-case loss must account for joint correlations, not simply the size of the variable support.

## 1. Exact fractional model

Every adaptive transcript leaves an affine flat of parity tapes with dimension r≥N−t; its image has support of variable locations J with |J|≥d_k(r). On a uniform completion from this flat, every variable location is equally likely to be 0 or 1. For a fixed real Z_j, minimizing over 2^q Z corrections is distance to the lattice coset Z_j+2^q Z. The two distances d₀,d₁ for residues 0 and 1 satisfy d₀+d₁≥1, because distinct 0/1 residues are unit distance on the circle of circumference 2^q. Therefore their mean squared residual is at least 1/4. Sum over all variable locations; no independence is needed because squared Frobenius norm is additive over locations. The worst completion is at least this mean.

Conversely the nested extremal flag of the generalized-weight theorem makes a fixed t-query bank possible: read the annihilator of the r=N−t dimensional sharp subspace, leaving exactly its coset. At each fixed location put the known bit; at each variable location put Z_j=1/2. Choose G=0. Every compatible tensor, without exception, now has squared residual exactly |J|/4=d_k(r)/4. This construction is valid already for B=1. It follows that adaptive querying cannot beat fixed linear reads in this minimax problem. Increasing q cannot improve the optimum either: high-divisibility corrections can move a real representative, but cannot contract the distance between the two parities.

For integral Z each of the two distances is an integer and their sum ≥1, so the average lower bound becomes |J|/2. An integral estimate of the known coset representative always gives worst distance at most |J|, hence d_k(r)/2 ≤ E_0(t) ≤ d_k(r). The exact integral radius requires the joint code geometry; replacing it with |J| would be unjustified. This is an additional example of a coarse marginal versus actual joint difference.

## 2. Robustness to a small fraction of exceptional completions

If a protocol must work on at least 1−ε of the uniformly possible completions in a transcript, ε<1/2, every variable coordinate has relative frequency of both bits at least (1/2−ε)/(1−ε). Its minimum mean squared residual in the good set is at least (1−2ε)/(4(1−ε)²). To see this, weighted squared distances under d₀+d₁≥1 have minimum at distances equal to the opposite probabilities, giving the Bernoulli variance. Therefore even discarding a small fraction of completions cannot reduce the required squared radius on all remaining ones below
```
(1−2ε)/(4(1−ε)²) · d_k(r).
```
This bound is valid for arbitrary dependence among raw comparisons and no independently supplied sign bits. It is a finite support-space analogue of allowing small Frobenius error without weakening the congruence read.

## 3. Concrete coarse-seed consequence

If a given parity observation model seeks a uniform squared real tolerance E with denominator precision B≥1, the exact number of linear parity reads is N−max{r:d_k(r)≤4E}. In particular keeping only half of the parity directions cannot drive the relative uncertainty below 1/6 of the 3^k-cell bank in squared Frobenius error, even with arbitrarily large divisible correction. This is a rigorous barrier to a proposed coarse parity certificate, not a proof that its actual prime tape reaches a bad completion. It also supplies the extremal optimal bank against which a more informative nonlinear raw-gap screen can be compared.

The older [coarse row-110 seed](shannon-gilbreath-row110-grouped-banks-exact-seed-upgrade.md) keeps parity and constrains real magnitude groups, not this abstract parity-only flat. The theorem identifies precisely what must be added to a linear parity-only certificate: actual integer restrictions capable of deleting the extremal uncertain subspace. [Marked block tensor entropy](marked_block_matrix_gluing_two_error_entropy_rate_20261213.md) shows a different way an average spectral error budget depends on the joint register. [The relay center's square-zero bank](shannon-relay-network-full-center-scalar-kernel-and-square-zero-bank.md) similarly shows that matching scalar receipts alone does not eliminate all living directions. These are structural analogies, not a transfer of the planar spectral theorem to the prime wall.