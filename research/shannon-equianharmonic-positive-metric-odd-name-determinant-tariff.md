# Positive-metric odd-name transport: sharp extra determinant tariff

2026-12-23. Extends the [minimal odd-name determinant gate](https://github.com/eliottcassidy2000/math/commit/43df58a6dfa3407108cdf340dcbbf599beb30464), the peer [arbitrary multiplicity algebraic price](https://github.com/eliottcassidy2000/math/commit/cd34885888e9e43f66171381b365cb030f520db6), and [positive fusion-frame metric](https://github.com/eliottcassidy2000/math/commit/01122b48b592b52b68b50e332578d14e331375c4). The equal-weight metric yields a strictly stronger obstruction than integral odd-name transport alone.

## Setup and theorem

Let k=2v≥4 be split even Clifford, d=2^v its simple rational module dimension, b copies of that module, plane rank n=db. Set s=sf(v+1) and ρ(s)=the product of primes 3 mod4 dividing the squarefree s (empty product 1). On the simple module choose a rational positive Clifford-invariant inner product H_0, for example by averaging over its finite normalized monomial orthogonalizing group, or the sum over unnormalized Clifford monomial maps with the corresponding rational inverse norm weights. Equip the b-copy multiplicity space with the fixed equal-weight Euclidean form I_b; take the canonical barycenter positive metric on both ambient halves, as in the fusion-frame theorem. We do NOT allow replacing I_b by an arbitrary rational positive form.

Allow an integral full-rank odd-name morphism that is a similarity of this fixed metric (positive multiplier t). Then on any integral lattice respecting the bank, its ambient determinant index is at least τ^n, where

 b odd: τ=s;
 b=2 mod4: τ=ρ(s);
 b=0 mod4: τ=1.

All three bounds are attained on a suitable common integral lattice without changing the chosen rational metric or the rational bank. In particular odd-name integral isometry of an equal-weight pair is possible iff s is a sum of two squares, whereas the unweighted algebraic even-multiplicity construction always admits an odd automorphism on a suitable lattice. Four copies always repair the positive metric as well. This is a positive height/determinant price, not only an isomorphism invariant.

## Proof, reduction to a fixed positive multiplicity norm

Let Γ be the normalized odd reflection lift on the simple bank from the earlier theorem, scaled so its square is ε s I, ε=(-1)^v. The product volume and difference generator are products of Clifford skew-adjoint vectors; hence Γ^*Γ=sI on the invariant inner product. It permutes extra slopes while preserving their sum, so diagonal action on both halves preserves the barycenter form up to the same factor s. The even-name unit lifts preserve this full metric (the explicit normalized double transposition and rechartings are isometries of the canonical frame; alternatively their finite group acts conformally on the unique irreducible metric ray and finite order forces multiplier 1). On b copies every named rational automorphism is the same P∈GL_b(Q) acting on both halves and all simple coordinates, by split Clifford centralizer. Thus up to an even isometry any odd morphism is Γ⊗P. Its similarity multiplier t exists exactly when

 P^tP = (t/s) I_b.

For an integral full-rank morphism in ambient dimension 2n, |det|=t^n is an integer. The metric and matrix are rational, so t is rational; taking prime valuations shows t is a positive integer. It remains to find the least possible integer t with r=t/s a rational Euclidean similarity multiplier in b dimensions.

For odd b, determinants give r^b a rational square, so r is a square. Therefore t≥s by prime valuations, and r=1, P=I achieves it.

For b≡2 mod4, r must be a positive rational norm from Q(i). Necessity follows from invariance of the Hasse symbol of the rational quadratic form I_b under isometry to r I_b: its Hasse invariant is multiplied locally by (r,r)^(b(b−1)/2)=(r,−1), since b(b−1)/2 is odd. At any prime p≡3 mod4, the norm of an unramified quadratic has even valuation, so v_p(r) must be even. Equivalently, the classical two-square criterion says r is a sum of two rational squares. Conversely for r=a²+c² use repeated two-square reflection blocks [[a,c],[c,−a]], each with square r I and P^tP=r I. To minimize positive integral t, each p≡3 mod4 in s must occur once, with no other primes required. Thus t=ρ(s) achieves the bound.

For b divisible by 4, t=1 is always achievable with a rational P satisfying P^tP=(1/s)I and P²=±(1/s)I. Here is an explicit construction allowing the common integral lattice, not merely an arbitrary similitude. If s is the sum of three integer squares, take a pure Hamilton quaternion q of norm s and use its left multiplication divided by s on four coordinates. Square is −1/s, and squared similarity factor 1/s. If s is not a sum of three squares, it is squarefree ≡7 mod8 by the three-square theorem; 2s is a sum of three squares. Use pure q of norm 2s and pure q' of norm 2, then P=L_q R_(q')/(2s). Left and right commute, giving P²=+1/s and squared similarity factor 1/s. Repeat the four-square blocks. These formulas include s=1 and preserve a rational positive Euclidean form without rescaling the multiplicity directions individually.

## Same common lattice, not separately optimized charts

Each achieving P has P²=±r I, so F=Γ⊗P has F²=±t I with t integral. It normalizes the finite even integral lift group (odd name conjugation preserves it; the multiplicity part commutes with the even lifts). Start from any common bank lattice Λ_0. Sum the finite even orbit of Λ_0+FΛ_0. This is a full lattice invariant under the even group and taken into itself by F. As each summand decomposes over every pair of named planes, so does the sum. The rational metric was fixed throughout; restrict it to the new lattice (and if desired multiply it by a single positive integer to make its Gram integral, leaving similarity ratios unchanged). The index is exactly t^n. This realizes every bound without changing the equal-weight metric between copies.

Examples:
- v=4, s=5, b=2: r=1/5 is a two-square norm, so the paired positive bank really has an odd integral isometry. At b=3, the unrestricted algebraic price from the peer is 5^16, but the equal-metric similarity price is 5^48.
- v=27, k54, 2v+3=57 nonsquare, v+1=28 has s=7, and the even Clifford is split. At b=2 an algebraic odd automorphism exists on an adapted lattice, but the equal-weight positive metric requires t≥7, hence index≥7^(2^28). At b=4 the pure norm14 and norm2 quaternion construction gives t=1, an exact four-copy positive repair. This is a literal 7 and 4 interaction in the name symmetry, not a statement about the Moore57 existence question.
- If the multiplicity metric can be chosen freely, two copies with diagonal form diag(s,1) admit a rational swap similitude of multiplier 1/s for every s. Thus the extra price reflects keeping the original equal-weight positivity rather than an obstruction to all positive metrics.

## Archive crosswalk

- [Signed octad tight frame in dimension35](https://github.com/eliottcassidy2000/math/commit/5f6c667cf789fe61882ce64cf910b136c94e6880): an actual marked frame requires its Gram constraints, not only rank. Here the metric is precisely the extra constraint that raises the odd-name cost.
- [Moore pentagon tight frame and cut energy](https://github.com/eliottcassidy2000/math/commit/d1fe779a2c6be4e5342bb2fc5fd091b89ef0ef18): positive energy equality can demand every named local cycle constraint, distinct from algebraic orientation freedom. Here the fixed multiplicity energy requires a rational norm packet.
- [Golden crown equal-energy frame](https://github.com/eliottcassidy2000/math/commit/4d928198313ca5d1638595d3319095cc18a640bf): equal row and column energy is stronger than an arbitrary rank-two factorization. The present similarity equation is an exact higher-multiplicity analogue with a complete arithmetic criterion.

No arithmetic shtuka, absolute Weil positivity, or unrestricted Erdős claim. This is a concrete gluing price under a specified positive frame, which should not be inferred from pairwise unimodularity alone.
