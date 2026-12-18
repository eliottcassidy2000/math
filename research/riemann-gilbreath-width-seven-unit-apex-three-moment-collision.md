# A width-seven unit-apex collision with three exact moments

Width counts gaps. Pin the first gap, last gap, and total span, and record the sign of every adjacent subtraction of the absolute-difference triangle. The fourth power sum of the cumulative offsets is necessary and sufficient at width seven over integer templates, even with a strict sign tape.

For every positive integer M take the two offset lists
```
0, 549M, 732M, 1966M, 2154M, 2920M, 5482M, 5997M+1
0, 549M, 748M, 1818M, 2328M, 2878M, 5482M, 5997M+1.
```
The four free entries before scaling have common moments 7772, 17567096, 42882156128. Their fourth moments are different. Both tapes, in order of the subtraction rows, are
```
-+-++- / +--++ / -++- / -++ / +- / -
```
The apices are exactly 1 and 484M+1. To verify uniformly, first set the unscaled end to 5997. All signs shown are already strict except the final zero in the first list. The end enters only the rightmost cell of each row, with coefficient ±1 on the relevant chamber. At unscaled end 5998 the lower signs are unchanged, and the two signed final subtractions are −1 and −485, starting from 0 and −484. Thus the whole open interval from 5997 to 5998, including its right endpoint, has the stated common strict tape. Set the normalized end to 5997+1/M, then multiply by M. Newton identities prove sufficiency: the four unknowns are the sorted roots of the monic quartic obtained from the first four power sums. The tape does not enter the sufficiency argument.

## Why the quartets exist

For H(x,y,z)=(x+y+z,x−y−z,−x+y−z,−x−y+z), the first three moments are 0, 4(x²+y²+z²), 24xyz. If x²+y²=(r²+1)z²/r⁴, replacing (x,y,z) by (rx,ry,z/r²) preserves those moments. Rational solutions come from rotating (1,r) by a rational orthogonal matrix and using z=r². Here the direct integral triples are **(−117,594,500)** and **(−130,660,405)**. Translation by 1943 and sorting give the two displayed quartets. This parametrization gives a rational mechanism for varying the ideal pair rather than searching endpoint spans.

## Wheels and the Rule 90 obstruction

If M is a multiple of a proposed finite odd wheel and all odd primes ≤ 16, the two lists have identical offset residues by position on that wheel, of types 0 and 1. Use offsets twice those displayed when talking about odd-prime gaps, so the mod-2 obstruction is absent and the *half-gap* apices are 1 and 484M+1. For separate copies translated by a common-wheel multiple beyond the first span, every small odd prime sees at most two residues and larger primes see at most 16. This is admissibility of the marked positions, not unconditional occurrence as consecutive primes. Excluding the unmarked positions by CRT with separate large guard primes and realizing the remaining admissible forms by Dickson would give such windows conditionally.

In contrast to the [width-six unit collision](https://github.com/eliottcassidy2000/abstract-structures/blob/b297fc85ee039fcb56c2c4c4c67a89fdfebd49d8/abstract-concepts/gilbreath-unit-apex-moment-collision-finite-wheels.md), no width-seven collision preserving the first moment and pins can have different apex parity: absolute difference reduces to XOR, and all eight coefficients in the seventh binomial row are odd. This remains true at every width 2^s−1.

## Exact real threshold at every width

Let n=w−3 be the number of free offsets. On any open strict sign chamber with fixed pins the apex is affine in the free offsets, say c·x+d. Its behavior on the fiber of the first n−1 moments is controlled by the monic polynomial P of the free roots: change just its constant by t. Roots stay simple, sorted and inside the chamber for small t, and the derivative of the apex is −Σ c_i/P′(x_i). This rational function of the roots vanishes identically iff all c_i agree (for n≥2): when adjacent roots x_i,x_(i+1) approach each other, the coefficient of the simple pole is proportional to c_i−c_(i+1). The converse is the first-moment identity. Thus a chamber with nonconstant c contains a genuine local real counterexample. Such a chamber exists at every w≥5: start with x_i=R^i−1, R>1. All iterated forward differences are strictly positive, and c consists of alternating signed binomial coefficients. Width four follows directly from the nonzero single free coefficient. Therefore the exact real threshold is w−3 at all widths ≥4. This does not construct integral collisions at every width: their free offsets would have to be ideal integer Prouhet–Tarry–Escott pairs and also pass the comparison-tape test.

Archive bridge: the [multipartite book construction for Erdős 1033–600](https://github.com/eliottcassidy2000/math/blob/main/05-knowledge/results/littlewood_erdos1033_600_prouhet_tarry_escott_shared_part_20261212.md) uses the same one-parameter family of root polynomials. There the observer is a sorted prefix sum; here it is the apex linear functional on a sign chamber. [Prior Gilbreath widths five and six](https://github.com/eliottcassidy2000/math/blob/e1956704f637a89c930e83fc6eb512dca7461033/research/heraclitus-gilbreath-moment-hierarchy-width-five-six.md) concern the same pinned template.

## Strict unit-apex collisions at every width ≥ 8

[The Pascal padding move](https://github.com/eliottcassidy2000/math/blob/8698d314bd1aff2df7719d003601b94ed2ddfaf8/research/gilbreath-ideal-moment-aliases-pascal-padding.md) also works with a **minimal** choice of terminal gap that preserves a unit apex. A separate width-seven seed with a strict tape and ordered edges is
```
0,45400,54480,93322,112860,199750,263310,335950
0,45400,55230,90610,115000,199572,263310,335950.
```
The free moments are 460412, 64314508184, 10382019516645248. The common sign rows are `-+-+-+ / --+-- / ++-- / +-+ / -- / +`. The old right edges from the gap row to the apex are
```
72640,9080,14250,29772,25746,7818,7692
72640,8902,11932,27416,17572,7216,1912.
```
The first dominates the second entrywise, strictly from their second entries onward. For an old edge a=(a_0,…,a_(w−1)), a common appended gap g>Σa gives positive signs down the whole new edge, whose entry at level j is g−Σ_(i<j)a_i. Choose g larger than both edge sums. The edge difference is the negative of successive prefix sums of the previous difference. Thus the ordering alternates, always with unequal sums. Intermediate gaps can be chosen larger than both sums and divisible by M, after first scaling the seed by M. For the final gap choose **one plus the larger edge sum**, which preserves every strict sign and gives apex 1 in one array and 1 plus a nonzero multiple of M in the other. At width eight the apices are 1 and 19408M+1. All previous offsets are multiples of M while the final offset is 1 mod M. For each fixed target width, choose M divisible by the desired wheel and all odd primes up to twice the number of offsets. This establishes joint admissibility exactly as above. No claim about a three-moment counterexample on actual consecutive primes is made.
