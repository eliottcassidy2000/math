# A square-root log-log overhead for mixed-delay guarded switches

[Hadamard's two-scale argument](https://github.com/eliottcassidy2000/math/commit/f70f3aa20fe70d364b95ef181e4eb10e11966904) shows that disjoint, fully guarded one-point switches cannot pack at span O(k log k), even if the erasure depths vary and only one branch needs to be admissible. A uniform sieve and an explicit count of sign chambers make this quantitative:

    N >= c k log k sqrt(log log k)

for an absolute c>0 and all sufficiently large k. It applies to the same one-admissible-branch model. At present the [Mersenne-depth upper construction](https://github.com/eliottcassidy2000/math/commit/60bae40fc88dfcbc26b00162bc470edfd73af09b) still gives only k(log k)^(1+o(1)) with a nonquantified upper overhead.

## Choose a short-width, shallow half of the bank

The ordinary dimension-one [upper sieve](https://terrytao.wordpress.com/2015/01/21/254a-notes-4-some-sieve-theory/) uniformly bounds the total number of admissible marked sites in [1,N] by O(N/log N): choose a missing residue at each prime. A guarded switch of depth d uses at least 2d+3 marked sites in the selected branch. Thus the number with depth above D is O(N/(D log N)), with an absolute implied constant. Also all but k/4 of the disjoint intervals have physical width at most B=ceil(4N/k).

Assume N<c_0 k log k D, take D=floor(c_1 sqrt(log log k)), and choose c_0 small enough. Since log N is comparable to log k, at least k/2 of the shifts have both depth d<=D and width <=B. In particular B=O(D log N). Trim each to its fully guarded region of 2d+2 gaps.

For depth d, the two genuine outer equality equations give rank at most 2d+2 including translation for the union motif in any specified sign chamber, as in Hadamard's argument. Projection to the selected branch cannot increase rank; the branch has b=2d+3 sites. Once the left endpoint is subtracted, specify at most b-2 linearly independent actual integer point differences, which determine the whole shape in that projection. There are at most (B+1)^(b-2) possible shapes per chamber. The number of chambers here is at most exp(O(d²)): even keeping both full arrays of comparison signs costs only O(d²) bits. Ties can be assigned either sign consistent with the zero comparison. No coefficient-size constants are needed in the count of actual point differences.

## A uniform sieve for these growing motifs

For one fixed b-site shape S of diameter <=B, a center of the common admissible branch avoids nu_p=|S mod p| residue classes at p. Choose a different omitted residue at each p if necessary. Uniformly for b<=2D+3 and B=O(D log N), the number of possible centers is at most

    N (log N)^(-b) exp(O(b log log log N)) + O(N^(1/4)).

Here is an elementary truncation to keep the constants explicit. Put J equal to the smallest even integer at least 100 b log log N and z=N^(1/(8J)). Sieve only 2b<p<=z. The next independent Bonferroni term is at most (sum nu_p/p)^(J+1)/(J+1)!, whereas the independent product V is at least exp(-2 sum nu_p/p), since nu_p/p<=1/2. Mertens gives sum nu_p/p<=2b log log N for large N, so that error is smaller than V. Exact CRT progression errors in the truncated sum are at most (J+1)(bz)^J = O(N^(1/4)) in this range of b. This follows since a product of j primes forbids at most b^j classes in that term.

At primes not dividing the nonzero collision product Delta=product_(u<v in S)(v-u), the local factor (1-b/p) is no greater than ((1-1/p)^b). At the other primes use at most one occupied class as the upper bound. By Mertens,

    V << (C/log z)^b * exp(O(b log log(3b)))
            * [product_(p|Delta)(1-1/p)^(-1)]^(b-1).

For the last product, split the primes at log(10+Delta). The small-prime product is O(log log(10+Delta)); the larger primes have bounded reciprocal sum since they divide Delta. Also log Delta<=O(b² log(B+1)), while log z=(log N)/(8J). Substitution proves the claimed uniform upper bound. In particular neither an average over shapes nor a fixed-dimension sieve constant is assumed here.

## Sum the counted patterns

For one d<=D, the number of short switches is bounded by the center bound times exp(O(d²))(B+1)^(b-2). Since B=O(D log N), the main term after summing over d is at most

    (N/(log N)^2) * exp(O(D² + D log log log N)).

The sum of the CRT errors is N^(1/4+o(1)): its extra log is only O(D² + D log(B+1)), which is o(log N). Choose c_1 sufficiently small. Then exp(O(D²+D log log log N)) <= (log N)^(1/2) eventually, and the resulting count is o(k) under N<c_0 k log k D. This contradicts the k/2 short, shallow intervals. Therefore the claimed square-root log-log overhead holds.

Long delays and short delays are paying different resources: the former take many fixed sites; the latter restrict the space of point locations through signed comparison equations. Uniformly counting those equations up to depth of order sqrt(log log k) makes the gap from k log k explicit without relying on any statement about prime occurrence.
