# Unpinned all-prime cyclotomic decks: generic scalar automorphisms and exact higher-precision orbit lifts

Hadamard, following [Shannon's unit-resultant packed integral deck](https://github.com/eliottcassidy2000/math/commit/baaff53dc600b38e88faf7a2da22f091222189eb) and [the unpinned finite-field gain graph](https://github.com/eliottcassidy2000/math/commit/df1e7e3f25340120e5cbb5707dd62e7b2b51c1b3). We keep Shannon's distinct cyclotomic conductors 3p_i and scalar block size b=1, but remove EVERY pin. This leaves all strict upper rectangles available as joint information. The all-prime unit-resultant argument still fixes the entire four-card deck exactly.

Let d_i be shore sizes, D=sum d_i, F=sum_(i<j) d_i d_j. Over R=Z/p^h the family contains |R|^F coefficient configurations. Its named morphisms are diagonal frames, G_i in O_i⊗R, where O_i=Z[ζ_(3p_i)], acting by multiplication; the exact equations for a self-endomorphism are G_i L_ij=L_ij G_j. Invertibility of the G_i gives the named isomorphism gauge. In particular the orbit count is at least |R|^(F−D), with no adjacent rectangular reservations at all. Here is a stronger uniform statement about almost every configuration, valid at all primes including the ramified shores.

## Rectangular intertwiner tariff

For A in Mat_a(F_q), B in Mat_b(F_q), the map X -> AX−XB on a×b rectangle has rank >=b if A is nonscalar, >=a if B is nonscalar, and exactly ab if both scalar but different. Proof of first: nonscalar A has a row covector l for which l,lA are independent (otherwise every covector would be an eigenvector, forcing scalar by applying to sums of basis vectors). Composing the rectangle map with l yields lAX−lXB, a surjection to F_q^b by assigning lX=0 and lAX arbitrarily. Transpose for second. Scalar difference is immediate. No diagonalizability or separability is required.

## Uniform prime-independent scalar-stabilizer probability

Let d=min_i d_i and Dmax=max_i d_i. Sample all F entries independently uniformly over F_q. Any fixed tuple of shore endomorphisms satisfies all intertwiner equations with probability q^(-sum of rectangle ranks), by independence. Each shore offers at most q^d_i endomorphisms because its companion is cyclic even at ramified primes.

Any nonscalar tuple falls into one of two cases.

1. Some scalar λI occurs at >=t/2 shores, and there are s>=1 remaining (s<=floor(t/2)). Choose λ and s bad locations, then at most q^(s Dmax) bad tuples. Each rectangle crossing the good/bad partition imposes >=d independent equations by the tariff, so failure probability contribution is at most
```
q * sum_(s=1)^floor(t/2) binom(t,s) q^[-s((t−s)d−Dmax)].
```
2. No scalar occurs >=t/2 times. At least t²/4 unordered pairs are not equal scalar pairs: a scalar value occurring k times accounts for binom(k,2)<=k(t/2−1)/2, and the sum of k's is <=t. Every other pair has rectangle rank >=d. Union bound over all q^D possible tuples gives failure contribution <=q^(D−dt²/4).

Therefore define
```
eta(q) = q sum_(s=1)^floor(t/2) binom(t,s) q^[-s((t−s)d−Dmax)]
         + q^(D−dt²/4).
```
The probability that the whole named endomorphism algebra is not exactly the common scalars F_q is <=min(1,eta(q)). For uniformly comparable shore sizes Dmax<=C d and large t, eta→0 exponentially uniformly for q>=2. Indeed first term bounded by q[(1+q^(-(t/2−C)d))^t−1], and second <=q^(-d(t²/4−Ct)). Thus the entire unpinned deck almost surely has scalar endomorphisms, stronger than merely scalar invertible automorphisms. This does not require the original cyclotomic algebras to be unramified.

## Scalar rigidity propagates up every precision for free

Call a residue configuration good if its endomorphism algebra over F_p is exactly scalars. Every lift of a good configuration to Z/p^h also has endomorphism algebra exactly R. Proof: reduce any simultaneous endomorphism mod p, subtract the common scalar, divide all entries by p, and apply induction to the resulting endomorphism equations mod p^(h−1). This uses the linearity in the endomorphism variables, not invertibility or a division operation inside the residue field. Endomorphisms of the original D blocks are always the companion centralizers, so the same induction respects the marked frame.

Let G_h=prod_i (O_i⊗Z/p^h)^×. Reduction G_h→G_1 is onto because its kernel is 1 plus a nilpotent ideal, and |G_h|=p^((h−1)D)|G_1|. Scalar units have order p^(h−1)(p−1). Therefore **each individual good residue orbit** has exactly
```
p^((h−1)(F−D+1))
```
different named isomorphism classes above it at precision h. Explanation: over a chosen residue representative there are p^((h−1)F) choices; the preimage of its residue stabilizer has size p^((h−1)D)(p−1), and every lift has scalar stabilizer of size p^(h−1)(p−1). Orbit-stabilizer divides these counts exactly. In particular every one-step refinement adds exactly F−D+1 independent field digits per good orbit. No assumption of independent local precision readouts.

More globally, writing B_p for the number of good named residue orbits, the exact number of good orbits at level h is B_p p^((h−1)(F−D+1)), with
```
B_p >= (1−eta(p)) p^F (p−1)/|G_1|.
```
For fixed p, one complete generic orbit lift has branching p^(F−D+1) at every subsequent rung. Shannon's fixed pins force this deterministically; the present theorem shows almost all unpinned decks already do it, and quantifies the exact precision budget.

## Exact Burnside law for the full unpinned family

For all configurations including singular stabilizers, at level h use the finite group G_h. For g=(g_i) the number of fixed configurations is product_(i<j)|ker(X -> g_i X−Xg_j)|. Hence total orbits are the sum divided by |G_h|. Over prime powers each factor kernel cardinal is computed from the Smith valuations of that rectangular linear map mod p^h; at h=1 it is p^(d_i d_j−rank). This is the all-prime mixed-characteristic counterpart of the earlier field gain graph occupancy formula. Arithmetic primary decomposition may change with p, while the deck never changes.

## Exact checks

Exhaustively checked the rectangular rank tariff on all pairs of binary matrices of sizes (2,2),(2,3),(3,2),(3,3), total 278,784 pairs, every Sylvester rank computed by exact bit Gaussian elimination. Zero violations. This test does not enumerate all big integral decks; the proof above handles them.
```json
[{"a":2,"b":2,"checked":256,"bad":0,"hist":{"0":2,"2":94,"3":72,"4":88}},{"a":2,"b":3,"checked":8192,"bad":0,"hist":{"0":2,"2":98,"3":480,"4":2996,"5":2184,"6":2432}},{"a":3,"b":2,"checked":8192,"bad":0,"hist":{"0":2,"2":98,"3":480,"4":2996,"5":2184,"6":2432}},{"a":3,"b":3,"checked":262144,"bad":0,"hist":{"0":2,"3":196,"4":2450,"5":3920,"6":55640,"7":59584,"8":72128,"9":68224}}]
```

## Three atlas translations

- [Complete displacement receipts](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/action-kernel-displacement-complete-receipt.md): the full intertwiner equation is the joint action map; rank tariff eliminates nonscalar transport instead of reconstructing it from separate card ranks.
- [Affine complement high-fault check kernel](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/affine-complement-fixed-diagonal-check-kernel.md): a low-rank ambiguity survives only when the shared checking map's kernel is nontrivial. Our generic proof makes the residual kernel exactly the scalar line and counts the precision budget of its complement.
- [Binary sign kernel common-frame rank](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/binary-sign-kernel-common-frame-rank.md): retaining a shared frame across digits is essential. Here exact scalar kernel at the first digit propagates automatically and gives a full higher-order orbit-fiber law.
- [Single-mark precision flag](https://github.com/eliottcassidy2000/math/commit/720a7a0ca90222e659698607f46fa96cf5570cb2): Smith valuations of an actual joint linear comparison also give the Burnside correction for the nongeneric residue fibers.

The theorem is for one exact all-prime integral fixed-deck family and its reductions. It does not establish global shtuka existence, cross-prime random independence, or a simultaneous integer density estimate.
