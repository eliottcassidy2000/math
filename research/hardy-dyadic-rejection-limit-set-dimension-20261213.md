# Dyadic rejection limits preserve the dimension of the binary phase orbit

Start with [Lagrange's finite-fibre atlas](https://github.com/eliottcassidy2000/abstract-structures/blob/1d42bef5f23b5eb4be832b50a4b829671a66040b/abstract-concepts/dyadic-fourier-prefactors-wrapped-gamma-and-finite-fibres.md). At a Gaussian two-peak signed block with θ/π rational, the normalized rejection at b=2^k is C(2^k α)+o(1): α is the value phase and the continuous prefactor C has period L. The cited proof supplies more than finite fibres: C is smooth between seams and has at most two stationary points in each open period (for zero quadratic phase it is sinusoidal there).

Let Ω be the limit set of 2^kα mod L. Then:

1. The rejection limit set is C(Ω) and has exactly the same **Hausdorff dimension** as Ω.
2. It is a full nondegenerate interval if the doubling orbit is dense. Otherwise it is compact, nowhere dense, of Lebesgue measure zero, and of dimension strictly below one. More precisely, if Ω misses a binary cylinder of length 2^(−r) in the coordinate α/L, its dimension is at most log₂(2^r−1)/r.
3. There are real signed two-peak blocks with rational peak angle whose dyadic rejection limit set is uncountable with exact dimension log₂((1+√5)/2). This example does not assert such a dimension for the specific 63:62 fair mixture.

## Proof

The cluster-set image follows by compactness and the o(1) estimate. The profile is globally Lipschitz (the residue-averaged absolute cosine is Lipschitz and its Gaussian weight is integrable), so it does not increase dimension. Off the finitely many seams and derivative zeros, countably many small compact subintervals suffice to cover the circle on which C has derivative bounded away from zero. It is bi-Lipschitz on each. Hausdorff dimension is countably stable, and the exceptional finite set contributes dimension zero. This gives equality.

The set Ω is compact and doubling-invariant. If it is proper, some binary cylinder of depth r has closure disjoint from Ω. Every point of Ω avoids that cylinder at every forward step. In particular one specific word is absent in successive disjoint r-bit blocks. For k such blocks there are at most (2^r−1)^k choices, each a cylinder of length 2^(−rk). This bounds Hausdorff dimension below one and gives the null and nowhere dense conclusions for the image. If Ω is the circle, continuity and nonconstancy give the full interval [min C,max C]. A dense forward orbit has dense tails, so its ω-limit is the whole circle.

## A golden-ratio example

Form a binary word by concatenating all finite words that avoid 11, doing so in stages of increasing maximum length and inserting a 0 between blocks. Every allowed finite word occurs arbitrarily late and no 11 occurs. The doubling limit set of its binary number x is exactly the compact binary set avoiding 11. The word is aperiodic, since it contains arbitrarily many distinct admissible words at each length; hence x is irrational. The admissible length-r block count is F_(r+2), giving upper dimension log₂φ for φ=(1+√5)/2. For the lower bound use the two-state Markov transition matrix P_ij=A_ij v_j/(φ v_i), where A has all entries 1 except A_11=0 and v=(φ,1). Every allowed cylinder then has mass at most a constant times φ^(−r). Dyadic covers (or the mass distribution argument for intervals of comparable size) yield the matching lower dimension.

To realize this phase in a signed block, put α=(π/2)x, v=2 tan α>0 and use P(z)=1+vz−z² (positive normalization is immaterial). On the unit circle, P(e^(it))=e^(it)(v−2i sin t). Its only maxima are at ±π/2 and are ordinary Gaussian maxima, since v²+4sin² t has a strict quadratic drop there. Also P(i)=2+iv has phase α, and the residue-averaged profile period is L=π/2. The dimension identity transfers the golden-ratio dimension to the rejection cluster set. This is an abstract real signed block, not a claim that every such phase arises from Bernoulli pair/triple tiles. The arithmetic question of whether a specific algebraic peak phase has a dense dyadic orbit remains separate.
