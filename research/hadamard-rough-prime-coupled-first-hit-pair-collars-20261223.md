# Coupled first-hit pairs: exact cancellation, forbidden cycles and logarithmic collars

23 Dec 2026. Extends [Gauss's signed first-hit compiler](https://github.com/eliottcassidy2000/math/commit/659965ac53a3636e0aee7045fdfb2af1cb794cbf), but works directly on differences of two named factors, rather than waiting for full equal exit registers.

Use its physical assumptions and notation: cubic linear rough triprimes in (P,P+H], centered logs x, epsilon=log(1+H/P), spacing g=log(B/(B-2)) with B=(P+H)/y² and y>=P^(1/4)sqrt(log P). The uniform gap g/epsilon tends to infinity. At each selected transversal center i there are three distinct opposite mates C(i) and a real residual:
    x_i = -(1/3)sum_{a in C(i)} x_a + r_i,
    r_i = (1/3) alpha_i dot t,
where t is the vector of centered physical product logs in [-epsilon/2,epsilon/2], alpha_i marks +1 on its three original product triples and -1 on its transverse triple.

## 1. Pair recursion and marked cancellation

Choose any bijection between C(i), C(j) for a pair of centers i!=j, pairing equal children to themselves whenever possible. Write d(i,j)=x_i-x_j. Then
    d(i,j) = -(1/3)sum_{a paired with b} d(a,b) + (1/3)(alpha_i-alpha_j) dot t.
Equal-child terms vanish *exactly*, with no further descent cost. If k=|C(i) intersect C(j)|, at most 3-k child pairs remain. The residual bound is
    e(i,j)=epsilon ||alpha_i-alpha_j||_1 / 6 <=4epsilon/3.
It drops to <=epsilon if one physical mark has matching coefficient in both alpha vectors (for example the same transverse triple). Thus the arithmetic residual and combinatorial overlap are independent marked credits.

Define a killed random walk on ordered distinct pairs: take a matched child pair with probability 1/3 each; coalescing pairs are killed; stop also when either endpoint has no chosen transversal or another selected boundary condition is met. At each interior pair keep its alpha difference. For any bounded stopping time T, exact iteration yields
    d(i,j)= E[(-1)^T d(X_T) 1_not_killed] +
            (1/3) E[sum_{s<T} (-1)^s (alpha_{X_s^1}-alpha_{X_s^2}) dot t].
The same identity holds for finite mean stopping times by boundedness on the finite original core. Its actual physical receipt is the signed occupation vector, not the unsigned expected duration: cancel all visits to the same product with opposite coefficients first. An upper bound on |d| is residual expectation plus terminal mass times the global log span D=log(B/y). This replaces the two separate first-hit times even when the signed exit registers differ.

## 2. A closed overlap kernel is impossible

Let K be any nonempty collection of ordered distinct pairs of centers, with a chosen child bijection for each, satisfying:
- each pair shares at least one child;
- every unequal matched child pair belongs to K.

K cannot occur in an actual sufficiently large rough core. Proof: pick a pair with max |d|=L>0. Its recursion implies L<=2L/3+4epsilon/3, hence L<=4epsilon. All distinct prime labels have |d|>=g; contradiction once g>4epsilon. If every pair shares two children, L<=L/3+4epsilon/3, giving L<=2epsilon. With shared physical marks, sharpen 4epsilon to 3epsilon and 2epsilon to 1.5epsilon. An equivalent killed-walk proof has mean survival duration at most three (or 3/2 for two shared children), independent of K's size.

There is a deterministic greatest-fixed-point deletion test for the graph alone: start with all ordered distinct center pairs which share a child. Delete a pair unless there is some allowed matching of the remaining children taking every noncoalesced child pair into the current set. Repeat until stable. Six possible permutations suffice at each pair. Any nonempty remainder is an arithmetic obstruction; the test does not assume square rank or short exit times on the original single-site walk. No converse is claimed. In particular, for two shared children the remaining pair is unique, so every directed cycle in this functional pair graph is forbidden. It is a relative comparison dynamics, not the usual single-site descent.

## 3. Finite pair collars

Take k=1 or 2. Suppose some distinct center pair has a complete depth-L matched descendant tree, meaning every uncoalesced pair at levels 0,...,L-1 consists of centers and shares at least k children (any matching with coalescence). Set rho=(3-k)/3<1. Iterating the uniform bound gives
    |d(start)| <= rho^L D + (4epsilon/3)(1-rho^L)/(1-rho)
              <= rho^L D + 4epsilon/k.
Therefore, if g>4epsilon/k, such a collar is impossible whenever
    L > log(D/(g-4epsilon/k))/log(3/(3-k)).
If D=0 no distinct pair exists; if D<=g-4epsilon/k, any positive depth already contradicts the inequality. For Andrica rough y, epsilon=O(P^-1/2), g~2log P/sqrt(P), D=O(log P), this exclusion length is (1/(2log(3/(3-k)))+o(1)) log P. Explicitly one-overlap coefficient 1/(2log(3/2))=1.23315..., two-overlap 1/(2log 3)=0.45512.... In a two-overlap chain the identity is literally d_next=-3 d_current+bounded physical residual; the maximal surviving length scales logarithmically even if a single-site walk has enormous mean exit time.

Mixed collars also have an exact test: propagate survival mass s_t (s_0=1), discarding equal pairs. For an L-layer complete collar, g<=D s_L+(4epsilon/3)sum_{t<L}s_t. The sharper named alpha receipt can replace the second term, using actual physical marks. This provides a finite, auditable target for combinatorial core constructions with sparse boundary, without requiring any unrestricted Collatz or Andrica assertion.

## Three atlas transfers
- [Neutral physical time in Collatz](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/collatz-variable-length-wheel-neutral-point-moment-read.md): here too a compressed duration is insufficient; the alternating signed occupation of actual rows is the exact receipt.
- [Silent swap coprime gluing](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/collatz-silent-swap-coprime-gluing-by-separated-reservoirs.md): common children are an exactly vanishing reservoir, unlike merely congruent terminal positions.
- [Action-kernel displacement receipt](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/action-kernel-displacement-complete-receipt.md): the pair relation preserves named displacements, not just rank. The greatest-fixed-point test isolates the self-supported part of that relation.

The remaining global target is to force one of these forbidden pair collars from complete rough-site coverage; this note does not claim that step.
