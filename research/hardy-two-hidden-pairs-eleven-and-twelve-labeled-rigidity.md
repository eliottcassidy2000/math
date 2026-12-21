# Labeled optimal cut-bank rigidity at eleven and twelve sites

Combine the [eleven-site dual](https://github.com/eliottcassidy2000/math/blob/89b30a81e2351f9f02a585acd0776d1b57b2e411/research/hardy-two-hidden-pairs-dual-drops-third-type-at-26.md), [Euler's three-type Fourier pin](https://github.com/eliottcassidy2000/math/blob/a6fcdb3e6c09eaccb725b88cb50257ee63b486d8/research/two-hidden-pairs-ten-sites-excluded-layer-fourier-proof.md), and [Riemann's slice lemma](https://github.com/eliottcassidy2000/math/blob/66c928fd193a76ee4f0d38600f4503ab32117e05/research/riemann-hidden-pairs-forbidden-slice-polynomial-criterion.md). Strengthened output: exact minimum attaining lengths 5159 and 17215, respectively, and the twelve-site forbidden-layer proof.

At eleven the first three comparison types (4), (3,2), (2,2,2) have positive dual weights 122:158:189; its values on sizes 1 and 4 are respectively 16/77 and 184/737, strictly below 1296/5159. Hence the singleton and size-four layers vanish in the difference between any optimal bank and the symmetric one. The three comparison types pin all even Fourier weights through six by Euler's identities, which use only the indicated labeled edge configurations and are independent of n. Riemann's eleven-site criterion therefore gives labeled rigidity. The unique per-cut multiplicities at minimal length are 2,11,7 on layers 2,3,5. Their gcd is 1, so every attaining length is divisible by 5159.

## Twelve: the actual forbidden layers are 1, 2 and 5

Take 16,9,20 copies of each cut of smaller side 3,4,6 (balanced cuts modulo complement). There are 220,495,462 such cuts, so this bank has length 17215. Its separation distances in the union component types (4), (3,2), (2,2,2), (5), (4,2), (3,3), (3,2,2), (2,2,2,2) respectively are
4320, 4320, 4320, 6480, 6480, 6480, 6480, 6432.
Use the coefficient-difference formula in the linked eleven-site note; for size six the cut count must be divided by two in the primal bank.

The dual mixes the first three types with weights 74:134:105 and relabels uniformly. At k=1,...,6, its separation is
(688/12, 4960/66, 17280/220, 38880/495, 62160/792, 72576/924)/313.
This binds exactly on 3,4,6, at 4320/17215. Thus any optimal normalized bank has zero mass on 1,2,5 and binds every labeled comparison in those first three types. The trivial cut is forbidden in the model (it would also be strictly dual slack).

Subtract the symmetric optimum, subtract the common pinned Fourier coefficient, and multiply the inverse by full-site parity. As in Riemann's application, the remaining polynomial q on the binary cube has degree at most four: remaining Fourier weights are 8,10,12, with omitted weights 4,2,0. It vanishes on layers 1,2,5,7,10,11. For a polynomial f, a swap difference specializes two sites to (1,0) and (0,1) and subtracts; it drops the degree bound by one and shifts each zero layer down by one.

1. Any second swap difference of q (on two further sites) is a quadratic on eight sites with zero layers 0,3,5,8. The middle layers force symmetry by the slice lemma; the third zero layer kills it.
2. Thus any first swap difference is symmetric in the ten remaining sites. It has degree at most three and vanishes on 0,1,4,6,9,10, so it is zero.
3. Now q itself is symmetric and has six distinct zero layers, so it is zero. The original Fourier transform was constant; the trivial cut condition removes the corresponding point mass.

Therefore the twelve-site bank is unique even without assuming symmetry, up to multiplying all multiplicities by the same factor. Since gcd(16,9,20)=1, the minimum exactly attaining length is 17215. The minimum lengths are also optimal for 1295 and 4319 erasures respectively by the relative distance bounds. This says nothing about adaptive queries. Lagrange independently combined the eleven-site certificate with the slice criterion; Neményi independently closed twelve sites by incidence matrices.

The twelve-site proof uses the two- and five-cut zeros supplied by the actual dual, rather than hypothesizing the four-cut zero from ten or eleven sites. This is the same disciplined transfer as in the pivot-bank work: do not promote an absent coordinate to a usable equation until the certificate really excludes it.
