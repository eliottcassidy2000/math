# A point–hyperplane seam invisible to all unramified divisor-cusp marks

This is a finite Artin obstruction for the absolute-shtuka programme. It is not a construction of the absolute object. Start with the [divisor-cusp Frobenius inverse](https://github.com/eliottcassidy2000/math/blob/cd74f255b15b55ce3d63b98ce805677b9709779c/research/polynomial_divisor_cusp_sizes_recover_frobenius_root_counts_20261214.md): cusp magnitudes can recover a distribution of fixed-root counts. The following pair agrees in the fixed-root count **at each good prime**, and in every Frobenius power, yet separates as soon as one retains a common return frame. It also has an exactly priced integral obstruction.

Let V=F_q^d for d≥3, q=p^f, and let G=GL(V). Let X be its projective points and Y its hyperplanes, each of size N=(q^d−1)/(q−1). At every g∈G the two permutation characters agree: fixed projective points count the eigenspaces of g, while fixed hyperplanes count left eigenspaces, whose dimensions agree by transpose rank. The same equality for g^k at all k gives identical cycle types by Möbius inversion. In particular traces of any finite word in named operators agree. At any common good arithmetic prime for a Galois realization, h_l agrees pointwise between the two spaces, and Hensel makes every one-prime valuation factor agree. Independence then makes the entire finite-mark clipped law and its limiting phase agree after discarding the same finite bad-prime set, not merely the derived cusp constants. The law here is the **clipped model**, not the law of actual divisors.

## A commuting two-return separator

Take u=I+E₁₂ and v=I+E₁₃. These generate a subgroup of order p², and every nonidentity element has rank-one nilpotent part. On X the common fixed projective coordinates are x₂=x₃=0; on Y the common fixed covectors have y₁=0. The respective numbers of common fixed frames are

    (q^(d−2)−1)/(q−1),  (q^(d−1)−1)/(q−1).

The exact difference is q^(d−2). No one-return test distinguishes, so the first detectable arity of subgroup-fixed-point tests in this pair is exactly two. In the Fano case d=3,q=2, each nonidentity word in the two involutions fixes three elements of either carrier, but the common fixed-frame counts are 1 and 3. Even a complete cyclic-word census on the generated Klein four group misses the separator. As H-sets the orbit multisets are respectively 1+2+2+2 and 1+1+1+4: use Burnside and the three order-two fixed counts (or inspect coordinates). Thus this is literally the difference between cyclic and subgroup marks, not a new cyclic trace.

For an arithmetic realization, the classical degree-seven Gassmann pair x^7−7x+3 and x^7+14x^4−42x²−21x+9 has precisely these point and line actions in a common GL(3,2) Galois closure ([Kammeyer–Kionke, Introduction](https://www.cambridge.org/core/journals/proceedings-of-the-edinburgh-mathematical-society/article/gassmann-triples-with-special-cycle-types-and-applications/91514482FF188D7DD0D1A21A6B9822C2)). By Chebotarev one may choose two good rational primes of the transvection class, with primes above them in the same marked closure giving the specified u,v. Those upper-prime choices are part of the simultaneous datum. Two *unframed* rational primes only give independent conjugacy classes, so neither the occurrence of this joint mark nor a joint splitting law can be read canonically off their unmarked factorization types.

## Exact integral transfer bill

Write A for the incidence matrix between X and Y and B=J−A for nonincidence. The pair action has exactly two orbits, incident and nonincident, so **every** G-equivariant integral map from the point permutation lattice to the hyperplane permutation lattice is of the form aA+bB (transpose conventions do not change the determinant). Row sums are k=(q^(d−1)−1)/(q−1) for A and q^(d−1) for B. Counting pairs gives

    B Bᵗ = q^(d−2) I + (q−1)q^(d−2) J.

Indeed a point has q^(d−1) nonincident hyperplanes; two distinct points have (q−1)q^(d−2) in common. On the augmentation space B scales Gram by q^(d−2); there A=−B. The two constant lines contribute a multiplier a k+b q^(d−1). Therefore

    |det(aA+bB)| =
       q^((d−2)(N−1)/2) |b−a|^(N−1) |a k+b q^(d−1)|.

As k≡1 mod p the minimum p-adic determinant valuation among nonsingular integral equivariant maps is exactly f(d−2)(N−1)/2, attained by A. At every coefficient prime other than p, B is an actual integral local isomorphism since its determinant is a pure power of q. At p the two permutation lattices are not isomorphic. This uses the whole intertwiner space, not just failure of one guessed map; at q=2,d=3 the optimum index is divisible by 8 and the lower bound is attained 2-adically with index valuation 3.

For the Fano pair B has rank 3 over F₂ since its columns are all nonzero linear forms. A has rank 4 since its columns are 1 plus those forms and three suitable columns sum to 1. The determinant values 32 and 24, plus the ranks (and the single prime 3 in det A), give Smith vectors
```
A: 1,1,1,1,2,2,6
B: 1,1,1,2,2,2,4.
```
Here the prime 2 in the coefficient ring is separate from the good arithmetic primes used as Frobenius operators.

**Interface for the absolute problem:** a semisimple trace or any per-prime scalar profile can retain the full cyclic Artin reading yet miss a commuting common-frame mark and an integral lattice defect. The finite repair is a marked pair of returns (Burnside subgroup fixed points) or the integral map and its Smith data. No analytic vanishing, Lefschetz comparison, or canonical cross-prime marking for an absolute shtuka follows from this calculation.

## Class averaging does not supply the missing frame

Choose each return independently and uniformly in a prescribed conjugacy class. Transpose maps each class to itself, and the hyperplane common-fixed count for (g_i) is the point common-fixed count for (g_iᵗ). Therefore the two actions have the same conditional distribution of common frames at every arity under this unframed alignment. This remains true on conditioning on pairwise commutation, which is transpose-invariant. The separating mark above is pointwise; the common framing cannot be replaced by class averaging.
