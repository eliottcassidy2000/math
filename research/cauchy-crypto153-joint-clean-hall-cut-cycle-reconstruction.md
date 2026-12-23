# Joint clean Hall-cut clock recovers relative matching cycle type, with one exact alias

Cycle 000153 (194/223). Read [source README](https://github.com/anthropics/crypto-notes/tree/a9d52cd52f439085d5bcb306a8c318cd258878e9/notes/000153-matching-monotone-exponential) and opening statement of tex/matching.tex on Hall-deficient cuts. This is a pure perfect-matching enumeration, not the source's monotone circuit/lifting proof.

Let M,M' be perfect matchings of K_(n,n). Relabel so M is identity and M' is permutation pi. For nonempty S of left vertices and T of right vertices with |S|+|T|=n+1, deleting S×T forbids a perfect matching. Call the rectangle clean for a matching when exactly one of its edges lies in the rectangle. Let B_pi(z) sum z^|S| over all rectangles clean for both matchings, including both shores' names.

## Exact polynomial

Write cycle lengths of pi as l_1,...,l_c, and let P(z)=prod_i(1+z^l_i). Then

    B_pi(z) = [z/(1-z)] [ n P(z) - 2z P'(z) ].

The apparent pole is removable since P is symmetric and 2P'(1)=nP(1). Equivalently

    B_pi(z)=sum_i l_i(z+...+z^l_i) prod_(j!=i)(1+z^l_j).
    B_pi(1)=2^(c-1) sum_i l_i².

Proof. Clean for M forces T=S^c union {s}, with s in S. Write b=|pi(S)\S|. The other matching crosses exactly b+[s in pi(S)] times. Hence joint cleanliness iff:
* b=0: S is a union of cycles and s is any point in S;
* b=1: one cycle is partly occupied by a single directed interval of length a=1,...,l_i-1, other cycles are full or empty, and s is the unique point of S not in pi(S).
There are l_i intervals of each proper length, and the full-cycle option supplies l_i choices of s. This yields the second display directly. Factoring P and using zP'(z)/P(z)=sum_i l_i z^l_i/(1+z^l_i) gives the first identity. Evaluation at z=1 in the factored sum gives the count.

## Reconstruction theorem and exactly one alias

The polynomial B_pi(z) determines the length partition uniquely at odd n. At even n its only ambiguity is one n-cycle versus two cycles of length n/2.

Indeed (1-z)B_pi(z)/z has coefficient (n-2k)[z^k]P at degree k. All coefficients of P are determined except possibly degree n/2. If n is odd we recover the whole product, hence each cycle length by recursively removing the factors of smallest positive degree (that row's coefficient is its multiplicity). For even n this same recursive procedure through degrees <n/2 recovers every shorter cycle. If any shorter cycle exists, the remaining total length is strictly below n and every remaining cycle has length at least n/2; therefore at most one remains, completely determined by the total. If none exists, the only two partitions are n or n/2+n/2. Their products differ by 2z^(n/2), exactly annihilated by n-2z d/dz. Thus they really coincide. In particular the unmarked clock loses precisely one possible central partition, not a generic cycle-histogram ambiguity.

## Named witness repair and many simultaneous matchings

For a jointly clean rectangle compare the named unique edges from M and M'. They share the right endpoint iff b=0. The generating polynomial of these rectangles is R(z)=zP'(z); it repairs the exceptional alias and indeed determines all cycle lengths by itself.

At z=1 the number sharing the left endpoint is likewise n2^(c-1): in the b=0 case such equality requires pi(s)=s; in the b=1 case it requires the single occupied interval to have length one. These alternatives together account for each of the n vertices in its cycle. The number sharing both endpoints is Fix(pi)2^(c-1), since only common fixed labels contribute in the b=0 case. Therefore identical numerical same-shore masses conceal very different physical marked witnesses.

More generally for any family of matchings M_0,...,M_k, normalize M_0 to identity and let the others give permutation generators. Joint clean rectangles with the same right witness endpoint for every matching correspond exactly to nonempty S invariant under all generators, and s in S. The polynomial is z d/dz prod_j(1+z^o_j), where o_j are sizes of the joint permutation orbits. The count is n2^(number_of_orbits-1). The common-edge count instead uses only the number of singleton orbits times that same power. Thus the named right-witness observer determines common orbit sizes, whereas a single edge-survival bit need not.

## Exact replay

For n=1..7 enumerate every permutation, every nonempty S and every s in S; set T=S^c union {s}, check the second intersection directly. All 5,913 permutations and 2,406,609 candidate rectangles agree with the polynomial and same-left/right/edge counts. Independent partition comparison through n=22 finds exactly the predicted one-cycle/two-equal-cycle ambiguity at each even n and none at odd n.

## Archive crosswalk and proof direction

* [Gilbreath polynomial offset-wheel robust Hall test](https://github.com/eliottcassidy2000/math/commit/c4106f3a07eafb2dc72b9981b77353997f322107) uses unavoidable Hall neighbors to force simultaneous offsets. Here clean joint Hall separators give an exact profile of physical matching witnesses; mere margin existence is weaker than recovering a named edge.
* [September S20 Collatz cycle reversal trace](https://github.com/eliottcassidy2000/math/commit/b37902bfa1ce1c6326f8c0dd96ac1036fc0f3028) retains cyclic block-sum multisets under reversal; our cyclic run clock likewise forgets order but recovers lengths except one explicitly classified alias.
* [Abstract balanced mismatch cycle Hall deficit](https://github.com/eliottcassidy2000/abstract-structures/commit/cf82491a592d2d140924dbdd7e96d299df09c350) relates matchable complements to named leakage and cubic charge. The b=0 and b=1 split gives a literal two-case model of how a clean witness can move between named shores.
* [Peer nine-clock mixed-excursion partner law](https://github.com/eliottcassidy2000/math/commit/f03d960be8f102ba4824e4b5216936c41bc34be7) distinguishes parity from surviving named partners. The common-edge Hall observer here is precisely proportional to the fixed-point count; right-witness profile instead reconstructs the cycle partition.

For Erdős #151-style local matching repairs, this proves that the entire clean-cut size profile can conceal the single vs double equal cycle seam; adding a named witness shore suffices to recover it. No arbitrary triangle-free pair-selection theorem or general circuit bound follows.
