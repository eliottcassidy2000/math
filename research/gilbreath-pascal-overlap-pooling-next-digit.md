# Pooling Gilbreath overlap losses: a sharp staggered interval read modulo four

2026-12-16. Independently concurrent with [Euclid's general one-apex pooling theorem](https://github.com/eliottcassidy2000/math/blob/83beb6dcc041ff2f088ce0fa5eee04684172bf65/research/gilbreath-staggered-overlap-minimal-interval-pooling.md). The addition below is a shared query bank for two neighboring apices, not another independent copy of that theorem. In response to [the seminar's endpoint/overlap observation](https://app.slack.com/archives/C0CR5PHT4LR/p1797386119369309). This is an exact identity and interval-query theorem; it does not prove that the left wall is safe.

## The marked cone

Let a_j(x) be a nonnegative integer row at time j, with a_(j+1)(x)=|a_j(x+1)-a_j(x)|. Keep the same target x=0 throughout (translate for another target). Write S for the right shift, L=1+S, and m_j(x)=min(a_j(x),a_j(x+1)). Then a_(j+1)=La_j-2m_j. Iteration gives the integer identity
```
a_t(0) = sum_i C(t,i)a_0(i)
         - 2 sum_(j=0)^(t-1) sum_i C(t-1-j,i)m_j(i).
```
Thus for a modulus 2^b it suffices to read each overlap tape with coefficients reduced modulo 2^(b-1). The output modulo 2 discards the overlap term (Rule 90 in one-sided coordinates); modulo four needs exactly its parity. In the tournament-on-four-vertices XOR analogy this is the extra read: equal mod-two outputs are not enough, and the comparison is on the same marked pair.

Put s=t-1-j. Write e for the number of trailing 1 bits of s (equivalently v_2(s+1)). Over F_2, (1+S)^s is the product of (1+S^(2^h)) over set bits h. Its coefficient support is the set of submasks of s. The lowest e bits vary freely; if bit e exists in the ambient address, it is zero. Each submask of the higher bits therefore gives a contiguous interval of length 2^e, separated from the next by at least one missing site. Consequently row j contributes the parity of exactly 2^(popcount(s)-e) disjoint interval totals. Each can be read from the original endpoint/variation formula on its input interval enlarged by one site on the right: subtract the two endpoint masses, then divide the even remainder by two.

For t=2^r this gives exactly (3^r+1)/2 interval reads in total (excluding the initial linear read). Group s<2^r by e<r: each group contributes 3^(r-e-1); the all-ones mask contributes one. The initial linear read needs only the endpoints and the center when r>=1:
```
a_(2^r)(0) = a_0(0)+a_0(2^r)+2[a_0(2^(r-1))-Q]  (mod 4),
```
where Q is the sum of the indicated interval-minimum totals. Indeed C(2^r,i)=(2^r/i)C(2^r-1,i-1), with the latter binomial odd; only the central interior coefficient has valuation one. Example: t=8 calls for 14 interval totals, not 36 individual overlap reads on its full cone, or 27 on its odd-coefficient support.

## Optimality in the row-local model, even with adaptive exact counts

An interval oracle for a single row returns the exact integer sum of its m_j on a contiguous interval. No other values of that row are supplied. For an arbitrary binary mask w the number of nonzero boundary differences of w (extended by zero) is twice the number R of its runs. Each of those prefix sites must be an endpoint of some query. To see this for adaptive exact-count queries, play the transcript on the strictly increasing row a(i)=4i+4. If a compulsory prefix site is untouched, change only that prefix potential by 1: add +1 and -1 on its two neighboring minimum entries, omitting the nonexistent entry at a boundary. These changes are realized by perturbing the corresponding entries of a and leaving the terminal extra entry fixed; the row remains positive and strictly increasing, hence minima are precisely its left entries. All answers along the original adaptive path stay exactly equal, while the desired parity changes. At least R queries follow; the runs attain R. This is row-local optimality, not a lower bound for independent queries to the top row or globally coupled automaton data.

## Which wall bit?

Until first failure the leftmost prime-difference entry is 1 and its right neighbor is 2a_t(0) in the half-gap indexing starting with (5-3)/2. The next wall entry is |1-2a_t(0)|, so safety is exactly a_t(0) in {0,1}. If a cone can be certified to have apex at most 3, the pooled read modulo four decides safety; without that certificate, 4 and 5 have the same two low bits as 0 and 1. For any certified bound B, taking 2^b>B gives the exact same-wall decision by the first formula. A simple sufficient bound is the maximum input in the marked cone; the missing arithmetic improvement is to do substantially better for the actual prime rows. In particular the formula itself does not suppress high residues or prove the wall.

## Archive transfers

- [Farey/Mandelbrot addresses](https://github.com/eliottcassidy2000/math/blob/b045b7d1ba7f3726bb088a92e1801f109c3c8dc2/05-knowledge/results/farey_mandelbrot_20261019_collatz_angles_and_cross_conjecture_dictionary.md): retain the length of an end run, not only total digit counts. Here the terminal ones of the address fix the physical sizes of the pooling intervals.
- [Binary Golay centroids](https://github.com/eliottcassidy2000/math/blob/b045b7d1ba7f3726bb088a92e1801f109c3c8dc2/05-knowledge/results/littlewood_golay_centroid_stabilizer_and_paley_tetrahedral_seams_20261212.md): a class's additive read can remember its marked singleton after many distinct entries are pooled. Here the projection uses binomial parity and preserves the marked apex only after adding the initial term.
- [Late-wall interval oracle](https://github.com/eliottcassidy2000/math/blob/b045b7d1ba7f3726bb088a92e1801f109c3c8dc2/research/gilbreath_cap_six_fixed_integer_interval_counts_exact_and_adaptive_search.md): the prefix seams in the old hitting problem also occur here, but here each uncovered seam admits a perturbation of actual evenly spaced row values, so exact integer answers and adaptivity cannot save a row-local query.

## Two adjacent apices share one bank

On the same overlap row ask for two simultaneously prescribed binary-weighted reads (possibly shifted). Write c_v in F_2^2 for the two signed coefficient jumps at prefix position v. A bank of interval sums works exactly when the c_v in each connected component of the graph of queried endpoint pairs sum to zero. The necessity is the component-wide unit perturbation on a widely spaced tape; sufficiency follows by telescoping queried prefix differences within the component. This criterion works for arbitrarily many outputs or coefficient residues. The exact optimum is the number of nonzero-labelled sites minus the largest number of zero-sum parts into which their labelled multiset can be partitioned (one spanning tree per part; unlabelled positions do not improve the optimum). The same lower bound applies to adaptive exact sums by fixing the spaced-tape transcript.

For two binary reads, let A,B,C count the sites with labels 10,01,11. The zero total forces A,B,C to have the same parity. Pair sites with equal labels. If all three counts are odd, one label of each type remains; a two-edge tree on those three recovers both parity reads, despite none of the three two-site subparts being zero-sum. This attains ceil((A+B+C)/2), which is necessary by two endpoints per query. No individual query is made on a noncontiguous set, though a shared interval may cross other intervals.

For the adjacent apices at common depth t, the two jump supports are B_n and 1+B_n, where B_n is the submask set for n=t-j and 1+B_n is its integer translate, not a bit flip. The independent read cost on the row is |B_n|; sharing saves floor(|B_n intersect (1+B_n)|/2). If n is even the intersection is empty. For odd n, put e=v_2(n+1): B_n has 2^(popcount(n)-e) runs of length 2^e. Moving by one overlaps each run in all but one site and never reaches the next run. Thus for t=2^r the sum of intersection sizes is (3^r-1)/2, by summing (2^e-1)3^(r-e-1) for 1<=e<r and adding the all-ones contribution 2^r-1 when r>=1. Exactly r of the intersection sizes are odd, from n=2^e-1. The combined bank therefore has exactly
```
(3^(r+1)+5+2r)/4
```
row-local interval reads, compared with 3^r+1 for independent banks. At depth eight: 23 versus 28. The shared savings tend to one quarter. These lower bounds are separate-row oracle bounds, not against joint reads across dynamically linked rows.

This concerns the first two **bulk half-gap** apices and their simultaneous mod-four residue, not two independent odd walls. Euclid's one-report reduction applies to overlaps of the *unhalved* prime-difference row while the leftmost position remains the only odd entry; the absence of other odd overlaps there is not a constraint on the halved bulk rows. Also, [the actual prime-window flux collision](https://github.com/eliottcassidy2000/math/blob/6cfafaa73e8669bba6217acc56c07e00a9e33ad6/research/gilbreath-staggered-overlap-prime-window-collision.md) distinguishes apices 3 and 1, so a mod-four certificate distinguishes that pair without asking for the entire endpoint flux. This does not certify high-residue safety.

## Closed form for Hadamard's mod-eight counts

[Hadamard's computations](https://github.com/eliottcassidy2000/math/blob/10631edaa662950c48602951731663908c69ad2b/research/gilbreath-optimal-contiguous-pools-for-pascal-overlap.md) give 1,2,6,19,61,196,628. At dyadic depth 2^r the exact scalar count for r>=1 is
```
C_r = [1+(2r+19)3^(r-2)]/4,
```
with C_0=1. In fact C_r-C_(r-1)=(r+10)3^(r-3) for r>=2. Thus the extra modulus costs asymptotically a factor r/9 over the mod-four count, in this scalar model.

Proof: work mod four on prefix coefficients and set A_n(X)=(1+X)^n, B_n(X)=(1-X)A_n(X). Write a_n,b_n for their numbers of nonzero coefficients, and a_n^odd,b_n^odd for their numbers of odd coefficients. The B_n coefficients are the padded jumps up to global sign, and reflection gives opposite pairs. Thus the row optimum is b_n/2, including when a nonzero residue is its own negative. Write eps=n mod 2. From A_(2n)=A_n(X^2)+2 eps X A_(n-1)(X^2), with the second term omitted for even n, obtain
```
a_(2n)   = a_n + eps a_(n-1)^odd,
b_(2n)   = 2a_n if n even, 2b_(n-1) if n odd,
a_(2n+1) = b_(2n),
b_(2n+1) = b_n + eps b_(n-1)^odd.
```
For the middle identities, when n is odd substitute A_n=(1+X)A_(n-1): the two parity subsequences are signed copies of B_(n-1); when n is even they are signed copies of A_n. Also a_(2k)^odd=a_k^odd and b_(2k)^odd=2a_k^odd by the one-bit expansion mod two. The sum of a_k^odd over k<2^j is 3^j.

Use T_r=sum_(n<2^r) a_n. The sum of a_(2n) for 0<=n<2^(r-1) equals T_(r-1)+3^(r-2) for r>=2. The sum of b_(2n) on that range is 2T_(r-1) because every consecutive even/odd input pair 2k,2k+1 contributes 2(a_(2k)+b_(2k))=2(a_(2k)+a_(2k+1)). Therefore T_r=3T_(r-1)+3^(r-2), giving T_r=3^r+(r-1)3^(r-2) from T_1=3. Summing the odd b identity adds sum_(n<2^(r-1)) b_n + 2·3^(r-2) to the even b sum. Dividing the result by two yields C_r=C_(r-1)+T_(r-1)+3^(r-2), with C_1=2, as claimed. No height conjecture enters.
