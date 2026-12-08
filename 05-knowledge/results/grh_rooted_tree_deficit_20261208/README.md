# Dirichlet GRH as a rooted-tree deficit

**Status.** The compact Dirichlet GRH proof has [independent verification](https://math.mit.edu/~drew/shortgrh/). This note proves a finite tree criterion equivalent to Dirichlet GRH. The known proof therefore gives the tree bound. We do **not** prove that bound independently from tree geometry.

## Turn the marked tournament relay into a parent-choice rule

Use the existing [weighted tournament relay](../dirichlet_grh_tournament_character_relay_20261208/README.md), with G=(Z/qZ)^×, g=|G| and U=X/2. For each unit residue a let

    W_a = sum_{n≤X, n≡a mod q} Λ(n)(1−n/X),    M=sum_a W_a.

Form the group G×C2, with N=2g vertices. The walker multiplies its G address and updates the C2 sheet by one of two alternatives: mass W_a for a,0, or U/g for a,1. Divide the resulting convolution matrix by L=M+U to get the doubly stochastic matrix P. Both alternatives have literal nonnegative marked-relay implementations; a uniform expected sheet is added rather than substituted for the arithmetic input. Define Q=P*P (here P is real). Q is a symmetric stochastic matrix whose transition weights are the relative addresses of pairs of independent one-step choices.

Fix a root. Independently at each other vertex choose a parent using its row of Q. The probability τ that all selected arrows drain to the root is the principal cofactor of I−Q by the matrix-tree theorem. Self-loops never count as tree edges. This is a finite one-out-edge model, in the structural sense of a rooted Collatz basin, not a statement about the integer Collatz map. In the uniform benchmark every vertex sends to every vertex with probability 1/N, and τ=1/N (there are N^(N−2) labeled trees compatible with the chosen root, each weighted N^−(N−1)).

On the character (χ,σ), σ=±1, P's eigenvalue is

    (A_χ + σ U 1_{χ=1})/(M+U),    A_χ=sum_a χ(a)W_a.

Thus the sheet-odd trivial character records M−U. All χ≠1 are retained on both sheets with the same A_χ, rather than losing the total mass when normalizing. If x_j run over the squared moduli of these nonconstant eigenvalues, the product of nonconstant Laplacian eigenvalues gives

    N τ = ∏_j (1−x_j),      Δ=1−Nτ.

The formula also holds with an extra zero Laplacian eigenvalue: the graph is then disconnected and every rooted-tree cofactor is zero. All x_j are nonnegative and at most 1; this is why different Fourier modes cannot cancel in the single cofactor.

## Exact arithmetic target and status

Put S=sum_j x_j. Then

    1−exp(−S) ≤ Δ ≤ S,     0≤S−Δ≤S²/2,
    S = [(M−U)²+2(g sum_a W_a²−M²)]/(M+U)².

The bounds follow from the product or from the first two union bounds for independent Bernoulli variables of means x_j. The identity follows from finite-group Parseval. Its second term is the exact excess of weighted same-residue **pairs** over the uniform share; it is always nonnegative. The classical fixed-modulus prime number theorem (partial summation) gives M∼U and stronger logarithmic remainder estimates. Thus the following single scalar estimate, for each fixed q and every ε>0, is equivalent to the centered-relay estimate:

    Δ_q(X) = O_{q,ε}(X^(−1+ε)).

Indeed small Δ makes S small by the lower bound. With L∼X this says that every A_χ−δ_χ U is O_{q,ε}(X^(1/2+ε)), changing ε by a factor of two as needed. The converse also holds. For completeness, the Mellin transform of the centered eigenvalue is −(L'/L)(s,χ)/(s(s+1))−δ_χ/(2(s−1)), initially in Re s>1. The bound extends it holomorphically to Re s>1/2. A zero there would give a nonremovable pole (the subtractive term only removes the principal pole at 1). The primitive functional equations then give critical-line confinement. In the other direction the standard GRH explicit formula for fixed q gives this smoothed estimate. This is Dirichlet GRH, not a statement for all automorphic L-functions.

One may use just the primes, replacing W_a by sum over p alone: the discarded prime powers contribute in total O(√X) by the elementary Chebyshev bound θ(y)=O(y) applied at X^(1/k) and summing k≥2. Thus the prime-only version is equivalent as well. The most concrete independent goal is to prove

    g ∑_a W_a² − M² = O_{q,ε}(X^(1+ε)),
    together with  (M−U)² = O_ε(X^(1+ε)).

The first is an upper bound on a pair count **after the exact quadratic main term is removed**, not just an upper bound of the right quadratic order. The second is the principal analogue. Bounds for the same-residue pairs only up to a fixed multiplicative constant are not enough. Every mark and denominator can be retained without assuming shell independence.

## Why no abstract tree bound closes it

The product gives an unconditional cap τ≤1/N. The whole problem is the nearly sharp **lower** bound that matches it. Indeed if M=U but all mass sits on one residue, the neutral sheet and all tree identities remain valid, yet Δ=1−(3/4)^(2(g−1)), independent of X. The normalized graph alone, its connectivity, the cap, and even exact total balance therefore cannot suffice. The counterexample rules out an inference from abstract stochastic/relay structure, not from prime arithmetic.

The [Rubinstein outline of the compact proof](https://www.math.uwaterloo.ca/~mrubinst/alpoge_claude_grh/rh-outline.pdf), §§8–15, explains why the real proof does close: the inert-prime contribution is repeated across changing theta lifts, the short forms span almost the whole space, and a prime-twisted product-formula lower bound controls the same Gram volume against the same large main term. The latter comparison uses Hecke L-values and Euler systems. The abstract matrix-tree cap supplies no stand-in for that arithmetic lower bound. The square-root number of lifts in that proof is not a claim of independent tree samples.

A viable next approach is therefore to prove the pair bound with actual arithmetic inputs, or to transfer the existing short/long comparison through a map that carries both its prime divisibility and its lower bound. Replacing the Gram determinant with a cofactor without carrying those inputs does not finish an alternate proof.

## Checks

The [replay](replay.js) uses exact integer cofactors and independently enumerates all parent functions for 40 small four-vertex test cases. It checks the collision identity and the hostile constant. For rounded prime weights at q=8 and X=10³,10⁴,10⁵ the deficits are about 0.002971, 0.0002751 and 0.00003109. These are controls, not a uniform estimate.
