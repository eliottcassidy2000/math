# Gaussian permanents: exact cycle-pack lifting and a weak-planting boundary

**Status.** The identities, the join counterexample, and the additive Gaussian
signal bound below are proved. The replay is finite exact. The 2026
anti-concentration result is external. No new #P-hardness claim.

## Keep the two problems separate

The formal [Aaronson–Arkhipov formulation](https://theoryofcomputing.org/articles/v009a004/v009a004.pdf)
uses independent **complex** standard Gaussians with E|G_ij|²=1; real
N(0,1) is a related ensemble. Estimation with high probability for a
random input is not worst-case approximation, and approximate hardness
is not the older exact random-self-reducibility statement. The
multiplicative formulation and the additive squared-permanent task that
arises in sampling should be separately specified (see Section 1.2.2).

[Koehler–Leung, Theorem 1.1](https://arxiv.org/html/2607.20329v1) gives the
full small-ball estimate for complex Ginibre: uniformly over centers w,
the probability |per(G)−w|≤ε√n! is at most min(1,nε²). For the real
ensemble the corresponding bound is O(n^(3/4)ε). Their Theorem 4.1 also
allows arbitrary independent additive shifts. Their key comparison uses
the *joint* cofactor vector in Laplace-transform order rather than assuming
overlapping minors independent. Thus the paper resolves PACC in both
models; it does not supply the stable worst-to-average reduction for
relative approximation. For the precision distinction see also
[Bouland–Fefferman–Hernández](https://arxiv.org/abs/2411.04566).

## 1. An exact Gaussian reading of the tournament fibre

Let T be a tournament with zero-diagonal adjacency A. Work in the algebra
R[z_1,…,z_n]/(z_i² : i≤n), with Z=diag(z_i). Write ε_sf for the **linear**
functional that adds all squarefree coefficients; it is not evaluation
as a ring map. For a directed cycle γ, let z_γ be the product of the
variables for its vertices. Expanding by permutation cycles in this algebra
gives
~~~
per(I+ZA) = exp(sum over γ of z_γ)
det(I+ZA) = exp(sum over γ of (−1)^(|γ|−1) z_γ).
~~~
Indeed disjoint cycles commute, overlaps vanish, and the k! orderings
cancel the exponential denominator. The determinant contributes its
usual cyclewise permutation signs. Multiply: an even cycle cancels
**locally**, irrespective of how many other even cycles appear. The
product keeps exactly disjoint odd-cycle packs with weights 2 per
cycle. Thus
~~~
H(T) = ε_sf( per(I+ZA) det(I+ZA) ).
~~~
The final equality uses [Grinberg–Stanley's positive cycle-pack formula](https://arxiv.org/abs/2307.05569).
This extends the old [permanent/determinant experiments](../../../04-computation/perm_det_23.py):
the invariant uses squarefree convolution and cannot be inferred from
equality of the two raw totals at small n. Ordinary averaging of the
two permutation sums kills odd permutations, not each even cycle separately.

Now put independent centered real or circular complex unit-variance g_e
on the directed edges. Define F_T by the above exponential compressed to
odd cycles, but replace 2z_γ by (√2) z_γ ∏_{e∈γ}g_e, then apply ε_sf.
Equivalently F_T is a sum over odd-cycle packs with amplitude (√2)^k
on a k-pack times its edge monomial. Its constant coefficient is 1.
The monomials of two distinct packs are orthogonal in L²: a
different edge has a centered independent Gaussian appearing on only
one side. Packs with equal edge set are the same since each used vertex
has precisely one incoming and outgoing arc. Hence
~~~
E F_T = 1,      E|F_T|² = H(T),       Var(F_T) = H(T)−1.
~~~
Moreover the homogeneous degree d energy counts exactly packs covering
d vertices with their weights. An extra factor u per cycle before
taking squared norms grades that result by cycle count too. This is a
way to separate the channels that are collapsed in the
[odd-cycle digit tower](../../../01-canon/theorems/THM-466-the-2-adic-digits-of-H-are-odd-cycle-collection-counts.md),
by changing the experiment, not decoding a single scalar. Compare
the [old private-row Wick obstruction](../../../01-canon/theorems/THM-2631-homogeneous-wick-channel-linear-decoder-and-private-row-no-go.md).
Equal H=9 examples C3→C3 and a suitable five-tournament joined to a
singleton have identical total energy but only the former has a degree-six
term. This distinguishes them without comparing every edge.

In the [poset tiling sprint](../poset_tiling_bigospeedrun_20261130/ROUND-4.md),
blue pairs are precisely those for which both readings are the constant
1. The degree-three energy of a partner is twice its triangle defect:
the quadratic blue-to-first-black barrier is literally a degree-three
variance barrier. Higher degrees explain why the Hamilton barrier can
be stricter than the triangle barrier. Neither the Gaussian inner product
nor knowing the total alone turns the partner into an unmarked function.

### A sharp qualitative warning: sparse lifting destroys the PACC scale

Take the ordered join of m copies of C3. No directed cycle crosses
between blocks. The resulting F_T is a product of m independent copies
of Y=1+√2 g_1 g_2 g_3. Its RMS is 3^(m/2). Strict Cauchy–Schwarz gives
ρ=E|Y|/√3<1, since |Y| is nonconstant. For any q∈(ρ,1), Markov applied
to the first moment yields
~~~
Pr( |F_T| ≥ q^m sqrt(H(T)) ) ≤ (ρ/q)^m.
~~~
So the natural tournament polynomial is **exponentially below its
second-moment scale with high probability**, despite using genuine
independent Gaussian edge coordinates. It cannot inherit a dense
Ginibre PACC theorem. The obstruction is the independent-block
product, not a lack of cancellation in a single directed triangle.

## 2. Which part of a Gaussian permanent can hide an exact instance?

Let G be dense iid centered real or complex standard Gaussian, and W
be a specified set of matrix coordinates. Orthogonal conditional
projection gives the exact identities
~~~
E[per(G) | (G_e : e∈W)] = per(G ⊙ 1_W),
|| E[per(G) | G_W] ||_2² = # perfect matchings supported on W.
~~~
All other monomials average to zero. In particular the supported
fraction of total squared signal is precisely #matchings(W)/n!, not
the fraction of the entries revealed. This applies to deterministic
support restrictions, not to adaptively chosen disclosure.

For deterministic A, expand per(G+tA)=Σ_{k=0}^n C_k(G,A)t^k. Orthogonal
matchings give a complete coefficient norm formula:
~~~
C_k = Σ_{|R|=|S|=k} per(A[R,S]) per(G[R^c,S^c]),
E|C_k|² = (n−k)! Σ_{|R|=|S|=k} |per(A[R,S])|².
~~~
Each G monomial has distinct coordinates; different complementary row
or column sets therefore give orthogonal terms. Distinct k also give
orthogonal degrees, including the deterministic top coefficient. By
Cauchy–Schwarz on each permanent, the sum of squared subpermanents
is at most k! times the sum of products of |a_ij|² over all k-matchings.
The latter is bounded by ||A||_F^(2k)/k!: all k! orderings of every
matching appear in the expansion of (Σ|a_ij|²)^k. As a result
~~~
||C_k||_2 / sqrt(n!) ≤ ||A||_F^k / sqrt((n)_k),
(n)_k = n(n−1)…(n−k+1).
~~~

This quantifies the cost of the most direct embedding strategy:
if ||A||_F≤r<1 and |t|≤1, Gaussian relative entropy and Pinsker bound
input TV by |t|r (real bound |t|r/2; complex bound |t|r/√2).
For every k≥1 Minkowski and the triangle inequality also give
~~~
|| sup_{|t|≤1} |Σ_{j≥k} C_j t^j| ||_2 / sqrt(n!)
      ≤ r^k / ((1−r) sqrt((n)_k)).
~~~
For k=floor(n/2), the bound is exp(−Ω(n log n)). The bound is uniform
on the disk for one shared G. The same high-degree invisibility in
relative units holds with high probability at any polynomial number
of fixed query points by small-ball for the shifted permanent and
a union bound. An even simpler exact check is A=aJ, where
E|C_k|²/n!=(n)_k|a|^(2k); a constant entrywise mean is not the same
as a constant Frobenius perturbation.

This is an energy boundary for reading high-degree layers from
**small additive mean shifts**, not an impossibility theorem for
all reductions or all interpolation. Anti-concentration ensures the
*whole* observed permanent is not too small; it does not amplify the
prescribed hard coefficient. A useful next target is a polynomial-size
plant whose hard payload survives at low Gaussian degree, and whose
joint queries still satisfy the actual oracle promise. A sparsity
gadget or a nonuniformly sampled shift cannot be treated as iid
Ginibre without such an argument.

Replay: [check.js](check.js), [receipt](receipt.txt). The benchmark uses
deterministic monomial orthogonality, not unstable Monte Carlo tail fits.
