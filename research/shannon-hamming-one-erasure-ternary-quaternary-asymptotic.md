# One-erasure Hamming anchor bases: exact ternary, even quaternary, odd obstruction, and general asymptotic

Continue [Cauchy's equality-partition anchor criterion](https://github.com/eliottcassidy2000/math/commit/e9697c957bb13ba3a033c2eec0e264a67ccd114c). Let D_q(k) be maximum number of coordinates in H(d,q) whose automorphism group is determined by k named anchors even after any one is erased. A coordinate is a partition of k named rows into q or q-1 blocks; deleting any row must leave at least q-1 blocks and every pair of coordinate partitions must still differ. The universal puncture upper bound is U_q(k)=S(k-1,q-1)+S(k-1,q).

## Theorems

- For q=3 the upper bound is attained for EVERY k>=2:
    D_3(k)=(3^(k-1)-3)/6.
- For q=4 and even k the upper bound is attained:
    D_4(k)=(2^(k-2)-1)(2^(k-2)-2)/6.
  For odd k>=5 it cannot be attained, and its deficit satisfies
    U_4(k)-D_4(k) >= ceil((binom(k-1,(k-1)/2)-2)/6).
  In particular D_4(5)=2 while U_4(5)=7. The k-odd general exact value remains open here.
- For all q>=4, D_q(q+1)=floor((q+1)/2). For all q>=5, D_q(q+2)=binom(q+2,3).
- For each fixed q, D_q(k)/U_q(k)->1; explicitly the relative deficit of an elementary construction is O(q^(5/2)/sqrt(k)+q^2 exp(-c k/q)) when k/q is large, hence asymptotic optimality also for q=o(k^(1/5)).

These are erasure-robust automorphism bases of actual product Hamming graphs, not graph isomorphism complexity results or a classification of the ordinary unlabeled tournament metagraph.

## 1. Exact ternary weighted check

Name alphabet F3. Every permutation is affine x->a x+b with a nonzero. Choose nonzero weights a_i in F3 with sum a_i=0; such a list exists for all k>=2 (append pairs 1,-1 and triples 1,1,1). Keep all words satisfying sum_i a_i x_i=0, except the constants. This equation is invariant under every alphabet permutation. It has minimum Hamming distance at least two, and after deleting any row it cannot leave a constant unless the original was constant (a single exceptional symbol violates the check because its coefficient is nonzero). For any punctured partition with at least two symbols, choose a labeled representative; the removed symbol is uniquely determined by the same equation, and all alphabet relabelings yield the same extended partition. Hence the puncture map is bijective for EVERY row, attaining U_3(k). All possible nonconstant words in the parity check have free S3 action; divide their number 3^(k-1)-3 by 6.

The first values at k=2,...,10 are 0,1,4,13,40,121,364,1093,3280; direct enumeration and all-deletion checks agree. Weighted checks are necessary for the uniform construction when k not divisible by 3; simply requiring an ordinary unweighted sum zero is not invariant under translations then.

## 2. Quaternary even sizes and projective reformulation

Name F2^2. Its full alphabet permutation group is AGL(2,2). For even k, the sum of vector symbols equal to zero is invariant under the affine action. It has minimum Hamming distance two. A codeword using exactly three labels has all three multiplicities even: writing the absent label parity as zero, total parity even and vector sum zero force all four parities equal. Thus no singleton in a three-block column can be erased. Conversely every punctured word with >=3 labels extends uniquely to zero sum; the resulting word uses >=3 and is valid for every erasure. This attains the puncture upper bound.

For all k, quotient each of the two component bit vectors by the constant vector. Let V=F2^k/<1>, dimension m=k-1, and let e_i denote the images of coordinate unit vectors. A partition into >=3 blocks is precisely a two-dimensional subspace W of V: choosing a basis yields an F2^2 word up to translations and GL(2,2) basis changes. Erasing row i is quotient by the line <e_i>. Thus admissibility says W contains none of the marked points e_i, and two W's cannot have the same projected 2-plane in V/<e_i>. This is a marked Grassmann projection packing.

For even k, the functional taking value 1 on every e_i is well defined because their only relation is sum e_i=0. The complete family of 2-planes within its kernel avoids all e_i and projects bijectively to each quotient; the count is the Gaussian binomial [k-2 choose 2]_2 as displayed. Direct checks k=4,6,8 give 1,35,651. This is the exact ternary-versus-quaternary orientation gate: at 3, weighted +/-1 exists for every k>=2, whereas the binary scalar check for the 4-symbol affine group requires even k.

## 3. Odd quaternary deficit from the binary folded cube

Let C be any admissible packing, D=U_4(k)-|C|. For each v in V write f(v)=number of selected planes containing v, and put f(0)=0 in this point-count convention. In particular f(e_i)=0. For v not in {0,e_i}, the quotient image is a fixed nonzero point. The number of its incident 2-planes in dimension m-1 is K=2^(m-2)-1 (odd). A selected W projecting to such a plane contains EXACTLY ONE of v and v+e_i, since W avoids e_i. Hence

    f(v)+f(v+e_i) = K-s_i(v),

where s_i(v)>=0 counts missing quotient planes through that particular quotient point. For each i exactly D quotient planes are missing. Each contains three nonzero quotient points, each with two lifts, so sum_{v notin {0,e_i}} s_i(v)=6D.

Call a nonzero vertex heavy if f(v)>K/2. Two heavy vertices cannot be adjacent by an e_i edge. The marked e_i generate the folded k-cube on V (the only relation is their sum zero), so by the peer's exact odd-k independent-set bound,

    #heavy <= 2^(k-2) - (1/2) binom(k-1,(k-1)/2).

The graph has k 2^(k-1)/2 edges; every heavy vertex takes k heavy-low edges, and thus at least (k/2) binom(k-1,(k-1)/2) low-low edges remain. Exclude the k edges incident to 0, where the formula for s does not apply. Every other low-low edge costs at least one unit of slack, since f is integral and K odd. On the other hand summing s over all i and v counts each such edge twice, and the total edge slack is 3kD. Therefore

    3kD >= (k/2) binom(k-1,(k-1)/2) - k,

as claimed. This is a quantified parity obstruction linking the exact folded binary deficit to the 4-symbol Grassmann model. The absolute deficit grows exponentially, although the relative deficit need not; see asymptotic below. It is stronger than merely noting no fully transverse hyperplane exists.

Small q4,k5: any admissible column must have four blocks, a double and three singletons. Columns with one double pair sharing a row collide upon erasing that row; disjoint double pairs are safe. Maximum two, so D4(5)=2, independently of the preceding weaker lower bound. In projective terms the five marked points form the five-point frame (sum zero) in PG(3,2). The remaining ten points are pair sums. Each valid 2-plane is a triangle of these pair sums, dual to a two-element subset of the five frame labels. Its conflict graph is the triangular graph J(5,2), complement of the Petersen graph. Thus the exact small repair is a Petersen matching structure, not just a coincident count.

## 4. Exact small-surplus caps in arbitrary alphabet

For q>=4,k=q+1, q-1 blocks would require each size >=2 (else erasing a singleton leaves only q-2); there are too few rows. Hence every valid column is one double and q-1 singletons. Exactly the matching constraint above yields floor(k/2).

For q>=5,k=q+2, q-1 blocks also impossible since k<2(q-1). There are two column types: a single triple, or two disjoint doubles. All binom(k,3) distinct single-triple columns are jointly valid: erasing a row within that triple leaves its unique double, and erasing a row outside leaves the triple. Two distinct triples cannot become equal under deleting the SAME row. For a selected double-pair column {A,B} (two disjoint two-element row sets), the four triple columns A plus either element of B, and B plus either element of A, conflict with it. Conversely a fixed triple T is forbidden by at most three selected double-pair columns: choose its internal pair A in three ways and let x be the third element. Two different selected columns containing A and with their second pairs both through x would collide upon erasing x. Therefore if M double-pair columns are selected, at least 4M/3 distinct triples must be excluded. Total size <=binom(k,3)-M/3. So all triples form the unique optimum. Direct all-deletion checks q=5,6,7 give 35,56,84 respectively.

## 5. Asymptotically sharp general alphabet construction

For any q, take partitions into exactly q blocks of size at least two, with all pairwise block sizes differing by >=3. Order their blocks by size to give canonical labels 0,...,q-1, and keep those whose label sum over k rows is 0 mod q. If two kept partitions became equal after deleting the SAME row, their canonical orders would be retained under that deletion (size gaps remain >=2), so their labeled words would differ in precisely one coordinate. This is impossible for the sum check. Erasure also retains all q labels.

At a fixed puncture position, start with any partition of k-1 rows into q blocks of size >=2 and gaps >=4. Label in size order; there is a unique symbol to append to make the sum zero. It retains gap >=3, so gives a distinct full codeword. Thus the code is at least the number of these good punctured partitions. For random iid uniform q labels on k-1 positions, conditioned on the combined count of two labels, their count difference is a symmetric binomial difference. Chernoff for the combined count and the usual maximal binomial atom bound give P(|N_a-N_b|<=3)<=C sqrt(q/k)+C exp(-c k/q) when k/q large. The probability any label count <2 is O(q(1+k/q)exp(-c' k/q)), absorb polynomial factor into a smaller c'. Union bound over pairs. Each partition of k-1 into q OR q-1 blocks corresponds to exactly q! raw words, so total U_q(k) has fraction P(number of active labels>=q-1) in q^(k-1)/q!; this denominator tends to 1 in the given range. We obtain the relative error bound above. This is deterministic use of stable canonical names, not assuming random label permutations or a perfect q-ary linear code invariant under all permutations. General exact q>=5 finite capacities between the small-surplus and asymptotic regimes remain separate.

## Archive links

- [Affine deletion kernels / compound rank](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/affine-deletion-kernel-and-compound-rank.md): preserving cross differences in a fixed encoder. Here weighted ternary erasure checks genuinely commute with all alphabet renamings.
- [All-prime projective dual cube for one erasure](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/all-prime-projective-frame-dual-cube-sharp-one-erasure.md): marked projective contractions retain physical direction labels. Here avoiding the entire binary frame gives the quaternary hyperplane construction and the odd Grassmann deficit.
- [Dyadic Walsh cell and balanced completion](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/balanced-clock-dyadic-walsh-cell-completion.md): parity of marked completion can leave a one-cell obstruction. Here summing the low-low folded edge slack yields a sharp-to-leading binary independent-set defect in a different observer.

No implication for arbitrary graph automorphism runtime, unrestricted Erdős problems or absolute shtuka existence.
