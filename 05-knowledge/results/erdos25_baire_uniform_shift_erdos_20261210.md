# Erdős #25: pointwise translates versus a uniform finite-window bound

2026-12-10. **Status: proved** reduction and measure/category dichotomy, not a solution to [Erdős #25](https://conjectures.io/problems/erdos25-erdos-25). Applies to natural and logarithmic counts separately; the open problem uses the latter.

Fix any sieve (a_i mod m_i) with finitely many rules of any bounded modulus, and shift all labels by one variable profinite center z∈Zhat. Rule i fires at n if m_i≤n and n≡a_i+z mod m_i. Let F_X(z) be the normalized log count of hits up to X (weights 1/n, denominator log X), or the normalized natural count (weights 1, denominator X). Put

    W = Haar(union_i {x≡a_i mod m_i}),
    L = limsup_{X→∞} max_{z∈Zhat} F_X(z).

For either choice of weights:

1. Almost every z has F_X(z)→W.
2. On a dense G-delta of z, liminf F_X(z)=W and limsup F_X(z)=L.
3. Consequently **either the convergence to W is uniform over all translated sieves, or a residual Haar-null set of translated sieves has no density**. In particular, proving existence for every fixed translate of one base sieve would already prove the uniform estimate for that whole family. The maxima in L can equivalently be taken over ordinary integer centers separately at each X.

For the base labels a_i=0 this turns the coherent-residue subproblem into an exact finite-window upper-bound problem: whenever the optimized center creates a fixed excess infinitely often, there exists one coherent profinite center with oscillating logarithmic density. The cutoff-dependent optimizing integers themselves need not form a coherent sequence.

## 1. Lower bound and good translates

Every fixed finite prefix has periodic density equal to its undelayed Haar mass, independent of z. Delays only affect n below the largest modulus of that prefix, and the periodic counting error is uniform in z (there are only finitely many translates modulo its period). The uniform lower limit for the full family is therefore at least W by increasing the prefix.

The undelayed count at z is the orbit average of 1_A(n−z) for the fixed profinite open set A given by the base union. Translation by 1 preserves Haar measure and is ergodic: all nonconstant characters have nontrivial eigenvalue, or one may average on finite quotients where translation is a full cycle. The pointwise ergodic theorem ([Birkhoff's theorem](https://pmc.ncbi.nlm.nih.gov/articles/PMC1076138/)) gives natural limit W for Haar-a.e. z. Partial summation gives its logarithmic limit W too. The delayed count is no larger, and the finite-prefix lower bound gives equality for both at those same shifts.

There is also an elementary mean identity: the Haar expectation of the hit indicator at n is the undelayed Haar mass for rules m_i≤n, since n−z is Haar. Thus the expectations of both normalized counts tend to W, independently of the pointwise theorem.

## 2. Translate a finite witness without losing its activation

For each integer X, F_X is locally constant and maximized; only finitely many residue coordinates are needed, and every simultaneous residue choice of z comes from an ordinary integer representative modulo their lcm.

Fix a target cylinder of modulus M and an almost-maximizing witness z at a large X. Choose h between 0 and M−1 so z+h lies in the target cylinder. Every hit n at z produces a hit n+h at z+h: the same residue difference is preserved, and its condition m_i≤n cannot be made false by increasing n. For the log count, the total weight lost in that injection is at most

    Σ_{n≥1} (1/n−1/(n+h)) = H_h,

with H_0=0. The new cutoff is X+h and the ratio of logarithms tends to one uniformly for h<M. For the natural count no raw weight is lost, and the denominator changes only by O(M). Thus arbitrarily large excess witnesses can be moved into every fixed cylinder, with unchanged limiting height. In particular for every u<L and every T the open set union_{X≥T}{z:F_X(z)>u} is dense. Baire and a sequence u increasing to L give the generic upper limit; no point can exceed L by definition.

For the generic lower limit, for every ε>0 and T the open set union_{X≥T}{z:F_X(z)<W+ε} is dense, since it contains the Haar-full good-translate set and every cylinder has positive Haar mass. Baire and the uniform lower bound give generic liminf W. This proves the dichotomy. The lower-limit argument could instead transplant low witnesses from the mean identity, by shifting the center *backwards* into a cylinder and injecting the shorter count into the original low count. The forward direction is what preserves delays on high witnesses.

This relates to the [independent profinite-window investigation](https://erdosproblems.ai/wiki/research/erdos_25/independent/profinite_shifts_and_long_windows), which treats coherent shifts and finite window witnesses; the extra reduction here is the category amplification across every translation cylinder, retaining the activation cutoff. The [recentered small-label bounds](erdos25_affine_reduced_labels_erdos_20261210.md) give some uniform estimates but do not bound L for arbitrary translated families. The historical [signed Collatz carry switches](https://github.com/eliottcassidy2000/math/commit/f32f4841b115a394339ec0f76781c24b2c9730f7) and [recent dyadic freeze counts](https://github.com/eliottcassidy2000/math/commit/b1380ea8136f50b3538ae99c0f9e90bb298f2373) are analogies for preserving an activation clock under a controlled change of address, not dependencies.
