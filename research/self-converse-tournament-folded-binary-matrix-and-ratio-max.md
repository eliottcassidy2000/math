# Self-converse tournaments are twisted binary matrices: exact fold and size-five maximum

The [two-rail congruence](https://github.com/eliottcassidy2000/math/blob/bab1c6f867ce405c76c215bb33b7f61b33330e9d/research/euler-self-converse-tournament-two-rail-gluing.md) and [twisted prime cycle-index inversion](https://github.com/eliottcassidy2000/math/blob/fe6a6f5f552f4289c2ad24b15f157c46673207b2/research/a000568-twisted-prime-cycle-index-converse-metagraph.md) have a direct object-level interpretation. It is exactly the two triangular rails plus a diagonal in the user's binary-square-matrix model, with a specific twist under reordering.

## The canonical fold

Write s_n for self-converse unlabeled tournament classes. Then
- s_(2m) counts simultaneous isomorphism classes of a tournament T and an undirected simple graph G on the same m vertices.
- s_(2m+1) counts the same, with one additional binary color per vertex.

Proof: the automorphism group of a tournament has odd order, since a nonidentity order-two permutation swaps a pair whose connecting arrow cannot be preserved. For a self-converse tournament its automorphisms and anti-automorphisms form a group of twice that odd order. There are reversing involutions, and all of them are conjugate by ordinary automorphisms: Sylow 2-subgroups have order two and are conjugate in the extended group, and a conjugator in its reversing coset can be multiplied by one of the two involutions to become preserving. Thus choosing a reversing involution up to ordinary isomorphism loses no unmarked classes.

A reversing involution partitions the vertices into pairs {i+,i-} and at most one fixed vertex (two fixed vertices would have to reverse their own edge). Orient the pair canonically i+ -> i-. The involution swaps i+,i-. For every two pairs:
1. the orientation i+ -> j+ determines the ++ and -- arrows and gives an ordinary tournament on the pair labels;
2. the orientation i+ -> j- is equivalent to j+ -> i- under reversal. It determines the mixed edges and gives one undirected graph bit.
The possible fixed center provides a binary color via its edge to i+; its edge to i- is then forced. These assignments are completely free. Conversely reconstruct all arrows by these rules, so every such folded object unfolds into a tournament with the designated reversing involution. An isomorphism of unfolded marked objects must preserve each canonical source endpoint, hence is precisely a simultaneous pair-label permutation preserving T,G and any colors. Conjugacy of reversing involutions gives the asserted unmarked correspondence.

In particular the automorphism group of the folded object is the centralizer of the reversing involution in Aut(unfolded tournament); the full unfolded automorphism group need not centralize every reversal. This distinction is the marked comparison.

## Binary square matrix geometry and the 64/12/88 echoes

Put the direction bits of T above the diagonal and the symmetric G bits below it. At even unfolded order there are m(m-1) independent bits; at odd order there are m^2, since the center supplies the diagonal. This is a genuine bijection between folded labeled objects and binary square matrices (or their off-diagonal entries). Under a pair-label permutation, however, the direction bit complements if its two labels exchange order, and the graph bit does not. This is an affine triangular relabeling, not ordinary simultaneous matrix permutation. In particular the elementary interchange of a pair of labels has no fixed folded direction bit, whereas ordinary binary square matrix permutation has fixed equal entries. The distinction accounts for the odd-cycle-only Burnside rule.

At m=2, the odd folded bank contains 16 binary square matrices, and swapping the labels flips the direction bit, leaving 8 unmarked classes. This is s5; ordinary A000568(5)=12, hence the merged size-five count is exactly (12+8)/2=10.
At m=3 the even folded bank contains 2^6=64 entries, and its two odd permutation types give (64+2*4)/6=12=s6. Adding a diagonal multiplies the identity contribution by 8 and each 3-cycle contribution by 2, giving (512+2*8)/6=88=s7.
Thus 64, 12 and 88 arise from an explicit matrix fold, not just shared labels. This does not equate the incidence relations of the previous 64 tilings with these folded matrices.

## Exact maximum of the self-converse/pairwise-converse ratio

Let a_n=A000568(n) and consider sizes at which there is at least one converse pair. The ratio self-converse classes / unordered non-self-converse pairs is 2s_n/(a_n-s_n). It is increasing with s_n/a_n. The size-five ratio is four, strictly greater than every other size.

Proof: n<4 has no converse pair, n=4 has proportion 2/4=1/2, n=5 has 8/12=2/3. The twisted-cycle table through n=11 in the preceding note gives, for n=6,...,11, the proportions
    12/56, 88/456, 176/6880, 2752/191536, 8784/9733056, 279968/903753248,
all strictly below 2/3. No further enumeration is needed. The folded labeled universe bounds s_(2m)<=2^(m(m-1)) and s_(2m+1)<=2^(m²). Every a_n is at least 2^binom(n,2)/n!. Therefore the proportion is at most (2m)! 2^(-m²) at even n=2m, and (2m+1)! 2^(-m²-m) at odd n=2m+1. Both bounds are already below 2/3 at n=12 and 13 respectively, and decrease along their rails thereafter (successive ratios (2m+2)(2m+1)/2^(2m+1) and (2m+3)(2m+2)/2^(2m+2)). In fact these sharper bounds already work from n=10,11; using the prior exact table avoids a separate cutoff test. This proves strict global maximality.

The theorem explains the observed five-point exceptional ratio using a finite folded bit budget and the absence of even label rotations, rather than projecting an early numerical pattern to every dimension.
