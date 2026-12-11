# Smallest anchored folded-profile aliases on every cyclic clock

This extends [the marked-runner reconstruction](https://github.com/eliottcassidy2000/math/commit/6ce21b17d0a86351bf3a97377da7ab6734d879dc) and the prime-power classifications in the seminar. On Z/N, an alias is a pair of 0-anchored subsets with identical folded indicators F+F* and ordered difference counts FF*, not equal up to the single global reflection. For every N the exact minimum cardinality is:

| Clock | Smallest alias |
|---|---:|
| Odd composite N, smallest prime divisor p | p+2 |
| N divisible by 4, N>=8 | 4 |
| N=2M, M odd and M>=5 | 5 |
| Prime N, or N=1,4,6 | no alias |

In the odd composite and 4-divisible rows every minimum data fiber consists of precisely four sets. The number of data fibers is (N/p-1)(p-1)/4 in the odd case and N/4-1 in the 4-divisible case. This concerns recovery of the cyclic labels, not a lonely-runner inequality.

## Algebra of a single sign split

Let D=F-F*, D'=F'-F'*. The folded profile forces the same unordered opposite pairs to be available. Write A=(D+D')/2 and B=(D-D')/2. Then A and B are antisymmetric with coefficients 0,+/-1 and disjoint supports, and equal pair counts are equivalent to AB=0 in Z[X]/(X^N-1). A genuine alias has A,B both nonzero. Each active antisymmetric pair costs one set element, in addition to the anchor. Any opposite pairs selected in full, or other selected self-inverse points, only spend more elements.

When B consists of one opposite pair +/-b, the equation AB=0 is exactly invariance of A under translation by 2b. For H=<2b>, A is constant on H-cosets. An active coset must be paired with a distinct opposite coset because A is antisymmetric, so |supp A| is at least 2|H|. The element b is not self-inverse, so |H|>=2. Therefore a three-element alias is impossible on every clock. A four-element alias must have one one-pair packet and one two-pair packet; here |H|=2, so b has order four. This requires 4|N.

## Sparse primitive-root relations on any odd modulus

If N is odd with least prime divisor p, a nonzero integral canonical coefficient vector of augmentation zero that vanishes at a primitive N-th root has l1 norm at least 2p. Here the coefficient vector has one coordinate per element of Z/N; canonical indices are needed to rule out formal X^N-1 multiples.

First, without the augmentation assumption the same argument gives lower bound p. Write N=p^k M with gcd(p,M)=1 and group the coefficients by their p^k CRT coordinate. The field of M-th roots is linearly disjoint from the p^k cyclotomic factor: the compositum has degree phi(N)=phi(M)phi(p^k). Hence vanishing forces the M-root evaluations of the p slices in each fiber modulo p^(k-1) to be all equal, by division by Phi_(p^k). If one common value is nonzero, there are at least p nonempty slices. If all are zero, any nonzero slice contains a root relation on M; induction proves the same lower bound (or no relation exists when M=1).

Now assume augmentation zero and l1 at most 2p-2, which is the only smaller possibility since the norm is even. If all slice evaluations are zero, the unconstrained lower bound on M rules out two nonzero slices, since its least prime is strictly greater than p. A sole nonzero slice has augmentation zero and is ruled out by induction. If any fiber has nonzero common evaluation, it is the only such fiber. Any other nonzero coefficient slice with evaluation zero would cost at least the least prime of M in addition to the p occupied slices, and is impossible. Among the p nonzero slices at least one is a singleton of norm one. Each other slice has norm at most p-1. Subtract the singleton coefficient vector from that slice: the resulting relation on M has norm at most p, strictly below M's least prime, so the two vectors coincide formally. (For M=1 this is immediate.) All p slices are therefore the same signed singleton, giving augmentation +/-p rather than zero. Contradiction.

Applying the lemma to an alias, one of A,B vanishes at the primitive root since their product does. It has at least p opposite pairs and the other packet at least one, proving the p+2 lower bound. On a prime clock the only nontrivial rational factor is the primitive one, while antisymmetry already kills the constant character, so neither nonzero packet can vanish there and there are no aliases.

## Attainment and equality fibers

For odd composite N take H of order p. Let A equal +1 and -1 on two opposite nonzero H-cosets, and let B be the signed opposite pair +/-b, where b is any nonzero element of H. Then A*B=0 by translation invariance, and their supports are disjoint. Read A+B and A-B, adding the anchor, to get p+2 elements.

At equality the primitive-vanishing packet uses exactly p opposite pairs and the other is a single pair. The period subgroup <2b> of the first packet has order dividing p (its distinct active cosets have to come in opposite pairs), hence exactly p. It is the unique H of that order. The entire p-pair packet has to choose one or the other full coset, and the support of the remaining pair is in H. This decomposition is forced by the folded support: a pair in H cannot be part of a full opposite-coset packet. Thus the four choices are the entire data fiber, indexed by one of (N/p-1)/2 opposite quotient pairs and one of (p-1)/2 opposite pairs in H.

For 4|N, N>=8 choose b=N/4, and choose two opposite non-self-inverse cosets of H=<2b>. Their full signed packet and the pair +/-b again give an alias. Every four-element alias has exactly this form, since H of order two and the opposite order-four pair are both unique. The N/2 quotient has two self-inverse cosets, so the number of fibers is (N/2-2)/2, each consisting of the four independent choices.

For N=2M with odd M>=5, choose two distinct pairs of nonzero opposite residues +/-a,+/-b modulo M. Make A periodic modulo M, signed + on a and - on -a. Make B anti-periodic under translation by M, with values +1 at b and -1 at -b, then opposite values on their shifts by M. Both are antisymmetric, both have four positions, and their supports are disjoint. Periodicity versus anti-periodicity gives A*B=0, yielding five elements. There is no smaller alias since 4 does not divide N. At N=6 there are only two opposite pairs in total, and at N=1 or 4 at most one; the previously proved lower bounds rule out aliasing.

Archive checks: [singleton cancellation](https://github.com/eliottcassidy2000/math/commit/5888ce911e3b65b69bdda3eafb140b7f8af2137c) suggested using a singleton slice as the formal comparator; the [13-adic homometric replica bridge](https://github.com/eliottcassidy2000/math/commit/9d8a2ee20f739c6111a89cc85efd0a40d9bf7aab) suggested making the packet construction genuinely reversible at the minimum size; the [composite multiplication-table replay](https://github.com/eliottcassidy2000/math/commit/48b8a901460a95312afa998932aacd361600f078) suggested separating smallest-prime and even-quotient mechanisms rather than treating all conductors alike.
