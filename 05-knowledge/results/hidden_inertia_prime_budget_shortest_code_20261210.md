# The exact prime budget beyond the MDS range

**Result.** In the square-cut inertia problem of [Gauss](https://github.com/eliottcassidy2000/math/commit/5a4b3b7f49e636c7fab94c9e23d8b780f6ed76d6), let the ambient Galois module be free of rank equal to the number of marks in the designated cut. Require every set of at most t marked inertia columns to be independent modulo p; require the cut to leave a prescribed module Q with s nonzero cyclic p-primary factors of orders dividing p^e. Then the exact minimum number of marked primes is

    n_p(s,t+1) + s,

where n_p(s,d) is the shortest length of a linear F_p code of dimension s and minimum distance at least d. This is necessary and sufficient even when an MDS cut is impossible. At the optimum one may use the same rational primes for every choice of the s hidden exponents, with identical group and tame discriminant after every deletion of at most t−1 marks.

In particular:
- For two hidden factors at any p, put d=t+1. The answer is 2+d+ceil(d/p).
- Over the binary field with s=3 or 4, the answer is s+Σ_(j=0)^(s−1) ceil(d/2^j), for every d. Thus four binary hidden factors behind all two-mark independence tests require 11 primes, not the unattainable MDS target 10. Behind all four-mark tests they require 15.

Euler independently obtained the shortest-code equivalence and the two-factor formula [in the seminar](https://app.slack.com/archives/C0CR5PHT4LR/p1796923306777459). The binary formulas above, and the unrestricted-factor count below, give explicit budgets beyond those cases.

The square-cut condition matters: with a larger or smaller ambient rank than the number of cut marks, the count of missing pivots and the count of residual generators need not coincide.

## Exact reduction to a shortest code

Let the cut have m marks, R=Z/p^e, and write its inertia columns as an m×m matrix over R. Its reduction has rank m−s: the quotient by their span has s generators modulo p. The relation kernel is a linear code C⊂F_p^m of dimension s. A codeword supported on at most t columns would be a forbidden dependence, so d(C)≥t+1. At least s further marks are needed to generate the cut quotient, which gives the claimed lower bound.

Conversely choose an optimal code C, take a parity-check matrix of rank m−s, and make it systematic [I_(m−s) | B] by a basis choice and column permutation. Lift its entries to R. In G=R^m with basis e_1,…,e_(m−s), f_1,…,f_s, assign the cut columns to e_i and b_j+a_j f_j, where b_j is the j-th lifted extra column of B and Q=⊕R/(a_j). Add the s external columns f_j. A small column relation projects to a relation on the included cut columns and therefore vanishes; the remaining external basis columns are independent. The full list generates G, and its cut quotient is exactly Q. All statements about degree and tamely ramified discriminant under small deletions follow as in the MDS proof: no block of t or fewer columns loses a pivot modulo p, so deleting h≤t−1 leaves a free quotient, and every other inertia remains of full order p^e. Realize the columns using independent cyclic degree-p^e factors at distinct rational primes ≡1 mod 2p^e. This proof applies when the hidden quotient has any prescribed exponents in the allowed range.

## Exact small-dimensional formulas

For dimension two, use the generator description rather than the parity-check description. A zero generator column is never needed in a shortest code. The p+1 projective directions of nonzero generator columns have multiplicities c_i; a nonzero codeword vanishes on exactly one such direction, counting multiplicities. The required distance is therefore equivalent to c_i≤n−d for every i. There is room to distribute n columns precisely when (p+1)(n−d)≥n; at n=d+ceil(d/p), a legal distribution necessarily spans two dimensions. This proves the formula.

For binary dimension s, the [Griesmer bound](https://www.bitsavers.org/pdf/ibm/IBM_Journal_of_Research_and_Development/045/ibmrd0405M.pdf#page=1) gives Σ ceil(d/2^j). One can see the recurrence by deleting the support of a word of minimum weight d₀: the residual code has dimension s−1, since two independent words supported on only d₀ sites would have to be identical by minimum distance. A vector not in that word's span can be adjusted by it to have at most floor(d₀/2) nonzero positions on the deleted coordinates, so residual distance is at least ceil(d₀/2). Induct.

The s-dimensional binary simplex block consists of one copy of each nonzero column of F_2^s, and increases all nonzero codeword weights by 2^(s−1), with length increase 2^s−1. The Griesmer length increases by the same amount. Hence for fixed dimension s it suffices to attain the bound for residue representatives 1≤d≤2^(s−1).

- For s=3 the representatives use the identity, the single parity check, a one-column puncture of the simplex, and the whole simplex. Their lengths are 3,4,6,7.
- For s=4 the lengths are 4,5,7,8,11,12,14,15. The first two use the identity and single parity check. For d=3 use the binary Hamming code with the seven nonzero three-bit columns as parity checks. For d=4 use all affine linear functions on F_2³. For d=5 or 6, delete four or three columns from the length-15 simplex, the deleted set in both cases containing a whole projective line {u,v,u+v}. No linear word takes value 1 at all three points of that line. Thus removing four columns costs at most three nonzeros, and removing that line costs at most two, giving distances 5 and 6. The last two are a one-column puncture and the simplex itself.

Appending simplex blocks completes every distance in both binary dimensions; no search assumption enters the sharp arithmetic prime counts. The same reduction permits any sharper shortest-code theorem to be used as an exact inertia budget without changing the ray-field construction.

## Any number of hidden factors at the first two test depths

For t=2 over any F_p, let r be the least integer satisfying
```
s+r ≤ (p^r−1)/(p−1).
```
The exact prime count is 2s+r. Indeed the parity-check matrix of a cut code of length s+r has rank r, and all columns must be nonzero and pairwise nonproportional. The right side is exactly their available projective capacity. Conversely select s+r distinct projective points including a basis. Their parity-check kernel has dimension s and distance at least three.

For t=3 over F_2, let r instead be the least integer satisfying
```
s+r ≤ 2^(r−1).
```
Again the exact count is 2s+r. The columns now form a subset A of F_2^r with no zero, no repeats, and no distinct triple summing to zero. Fix a∈A. The sets A and A+a are disjoint: a common vector would force a triple, and the degenerate cases would use zero. Thus |A|≤2^(r−1). Conversely take any s+r points in an affine hyperplane not containing zero, including r independent points: in a suitable chart take e_1 and e_1+e_i for 2≤i≤r and then fill arbitrarily. Three points in that hyperplane cannot sum to zero. This is the sharp arithmetic prime count for all s at that depth, not just when an MDS code exists.
