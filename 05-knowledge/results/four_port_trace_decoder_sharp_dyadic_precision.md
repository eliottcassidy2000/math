# The four-port arrow decoder has a sharp dyadic threshold

[The marked four-port construction](https://github.com/eliottcassidy2000/abstract-structures/commit/8605869ba43f06bd3f8ba29dff86eeba0dbca012) produces the differential fourth trace D_S(x,y)=64 x^T S y, where S is an odd regular signed tournament and x,y are sign vectors of sum 1. Its exact least power-of-two modulus for universal recovery is **1024=4^5**. Modulo 512 the entire differential bank is identical for all regular tournaments of the same order. The result concerns this differential bank, not the two individual raw traces or arbitrary higher words.

Let n=2m+1≥3. Write x=1−2 1_A and y=1−2 1_B with m-subsets A,B. Since S1=0 and 1^TS=0,
    D_S(x,y)=256 · 1_A^T S 1_B.
Modulo 2 the cut sum on the right is m²−|A∩B|, because all off-diagonal signs are 1 and the diagonal is zero. Hence the differential mod 512 is entirely fixed by the marked fans, not by S.

For two named regular boards S,S_0, put H=(S−S_0)/2 mod 2. The matrix H is symmetric with zero diagonal (alternating in characteristic two), and H1=0 since the two integer row sums vanish. The differential difference mod 1024 is exactly
    512 · 1_A^T H 1_B.
On V=F₂^n/span(1), the classes of the m-subset indicators span V. To see it, for any i≠j compare two m-subsets differing by the swap i↔j, which yields e_i+e_j. These generate the even-sum hyperplane. Its image in V is all of V because n is odd, so 1 is odd-sum and splits off. Thus choose n−1 such subsets whose classes form a basis. The bilinear pairing on the unordered basis pairs is exactly the full alternating form H on V. This recovers every entry of H. Each off-diagonal entry of H says whether the corresponding arc was reversed relative to the named reference S_0, and hence recovers S itself. The same chosen basis works for every regular S at that order; at most binom(n−1,2) differential reads suffice.

This is also the full dimension of the linear ambient difference model: an alternating form on V has binom(n−1,2) independent bits. The actual tournament differences span it, because reversing a directed triangle preserves regularity, and any given named triple is realized cyclically in some relabeling of one regular board. The resulting triangle vectors generate the binary zero-row-sum cycle space of the complete graph. This does not claim a sharp lower bound for adaptive nonlinear reconstruction on the smaller set of valid boards, only the exact modulus obstruction and the optimal dimension for linear ambient recovery.

The two-port spectra can miss all the arrows, and the full four-port differential can recover them; at the dyadic intermediate level it matters whether the congruence is modulo 512 or the next power of two. This is a finite arithmetic gluing test, not a global shtuka construction.


## With the old even spectrum known, an individual fourth trace gains one digit

The previous threshold deliberately used the **difference** of the two fourth traces. If the marked S² is known (in particular for a doubly regular core), an individual trace has sharp threshold **512** instead of 1024. More precisely for the two boards there is a computable common term G(S²,x,y) such that
    tr(B_±^4)=G(S²,x,y) ± 32 x^T S y.
In the squared-block expansion, ||S²−CC^T||² and ||SC||² use only S². The terms ||D_±²−C^T C||² and ||CD_±||² are independent of the sign, by the orthogonal cross-block argument in the linked four-port note. The only sign-dependent contribution is 4〈SC,CD_±〉. With Q=(1,−1)(1,−1)^T and a=x^TSy, the upper cross block of C^TSC is aQ and the lower is −aQ. Thus −tr(C^TSC D_±)=±2a tr(Q²)=±8a; this gives the 32 factor. Consequently after subtracting G, the argument above recovers exactly one binary alternating-form bit from each trace modulo 512. Modulo 256 these terms are the same for all boards of a fixed S². In a class with at least two choices (for example S and −S in any nontrivial doubly regular order) that obstruction is sharp.

This explains why retaining a marked known-even sector can be better than differencing it away: the difference avoids calculating G but spends one extra dyadic digit.


## A cyclic fan frame corrects one bit at the sharp modulus on every odd order

[The real tight-frame decoder](https://github.com/eliottcassidy2000/math/commit/e1c3428064eb9a7626ed98b870ca72a5d50f2814) corrects a single erroneous pair when all n fans are retained. At the sharp dyadic modulus there is a frame that works for every odd n and does not require any separate doubly regular board. Take all n cyclic shifts of the m-subset {0,1,...,m−1} in Z/n, n=2m+1. Let P be their matrix of subset indicators. The normalized difference bits are M=P H P^T over F₂.

The circulant P sends the constant vector to m times itself and is invertible on the even-sum space W. Indeed over a splitting field of x^n−1 (separable because n is odd), its eigenvalues off the constant are f(z)=1+z+...+z^(m−1). For a nontrivial n-th root z this vanishes only when z^m=1, impossible since gcd(n,m)=1. Thus on W this measurement is a bijection on alternating forms. The full M has zero diagonal and M1=0. Conversely every alternating matrix with zero row sums is a possible M in the ambient linear model, by inverting P on W. This is exactly the binary cycle-space code of the complete graph: a single flipped measured bit gives syndrome one precisely at its two incident vertices, and corrected data invert to H. In noiseless mode one full row can be omitted and recovered from the others. The code has minimum distance three, since every nonzero cycle-space vector needs at least a triangle, and triangles occur in the ambient linear model. This distance assertion does not require every ambient difference to be a feasible difference of two actual tournament inputs.

The need to choose an integral frame is real. If instead the fan indicators come from the in-neighborhoods of a separate doubly regular board of order n, their matrix P_0 satisfies
    P_0 P_0^T = [(n+1)/4] I + [(n−3)/4] J.
For n≡7 mod 8 its product is zero on W modulo two. In fact at this modulus the named reference board and its converse are indistinguishable in that particular frame: their H is J−I mod two, an identity on W and zero on constants, so P_0 H P_0^T=0. Thus an exactly tight real frame can fail even on actual tournament inputs at the sharp dyadic digit, whereas the cyclic interval frame gives a one-bit-error-correcting observer at every odd n. The same construction applies to the single-trace variant at modulus 512 when its known-even contribution can be subtracted.


## Every ambient binary difference is an actual difference of regular tournaments

The [forest-erasure criterion](https://github.com/eliottcassidy2000/abstract-structures/commit/84e54039f124b3c986fc6b9372acd0f77c4d6dd4) describes the ambient linear cycle-space decoder. For the sharp-modulus cyclic interval frame it is also exact on **valid tournament inputs**, not just on formal linear perturbations.

Let H be any binary symmetric zero-diagonal matrix with H1=0 on an odd named set. Its support is an even-degree graph. Its edge complement also has all degrees even, because the full degree n−1 is even. Orient each graph separately by directed Euler circuits in its connected components (isolated vertices are harmless). On their union every vertex sends out half of its total n−1 edges, so the resulting tournament is regular. Reverse the edges of the support graph, keeping its complement unchanged. The second tournament is also regular, and their normalized signed difference is exactly H. This proves that the entire linear difference space, and hence the whole measured binary cycle space under the invertible cyclic interval frame, is realized by pairs of actual boards.

Consequences at the sharp modulus, with known sign baseline removed:

- **Nonadaptive bit count.** Every linear set of measurements of rank below binom(n−1,2) has a nonzero kernel element realized by an actual pair; in particular fewer than binom(n−1,2) prescribed fan-pair bits cannot give universal recovery. A basis of fans gives equality. This does not assert the same lower bound for adaptive decisions whose query choices depend on values.
- **Exact erasure criterion.** A specified missing-edge set can be repaired for all actual boards iff it is a forest. A cycle in it is an attainable difference and is therefore a true counterexample, not only an abstract codeword.
- **Exact error/erasure criterion.** If the omitted edges form a forest, contract it in the complete probe graph, retaining parallel edges and loops. The punctured code distance is the girth of that multigraph (with a loop of length one, parallel pair of length two). Indeed a circulation projects to a circulation on contraction, and each cycle there uniquely lifts across the forest. Since all differences are realizable, a worst-case guarantee for e adversarial bit flips on the observed edges holds iff 2e is strictly below that girth. For a single erased edge and n≥3 the resulting parallel pair has length two, so one-error correction fails on actual regular boards: a measured triangle containing the erased edge punctures to a two-bit difference, which an adversary can make equally close to either board. With no erasure the exact minimum distance is three.

These thresholds refer to the binary orientation digit after normalization, not to arbitrary real noise or an assumption of independent errors. The Eulerian decomposition supplies the physical odd-order counterpart to the linear syndrome calculation.


## Two erroneous bits need logarithmically many additional modular fans

[The exact-valued decoder](https://github.com/eliottcassidy2000/math/commit/cd5ec03d365cdbadb6503fc76a0f77509fd8e94b) can correct two faulty readings with a constant number of extra fans. At the sharp binary orientation digit there is a genuine difference: starting from the cyclic interval frame, the optimal order of *additional* legal fans is Θ(log n). This concerns the modular observer, not exact-valued readings with many possible symbols.

Keep all original n fan pairs. Write w_l in F₂^n/span(1) for the coordinates of each additional legal fan in the original cyclic frame, choosing either representative. Its paired readings to the old fans are the vector M w_l. The fingerprint at old fan index i is (w_l(i))_l, up to global flips of its individual entries across all indices. Measurements among the extra fans are w_j^T M w_l; they are optional for the sufficient construction below.

The exact criterion for distance at least five is that all fingerprints are distinct **except possibly one value occurring twice**. Indeed the only nonzero cycle-space differences of weight at most four are triangles and four-cycles. A triangle is killed by all extra cross measurements if and only if its three labels share a fingerprint. A four-cycle is killed if and only if each opposite pair shares a fingerprint; hence two repeated pairs suffice. Such a difference also vanishes on all extra-to-extra measurements. Conversely when neither coincidence occurs, any old weight-three or weight-four difference has a nonzero vector M w_l of even Hamming weight (since M1=0), adding at least two changed extra readings. A larger old weight already suffices. Every ambient difference is realized by actual regular tournaments by the Eulerian splitting argument above. This proves necessity and sufficiency, even if the extra-to-extra readings are included. In particular 2^r≥n−1, so the number r of extra fans is at least ceil(log₂(n−1)).

Legal fans achieve an upper bound O(log n) without assuming we can prescribe arbitrary fingerprints. Choose each added m-subset independently and uniformly, n=2m+1. For any two fixed old fan indices their distinguishing bit is the parity of the intersection of the random subset with a nonzero even-weight vector v: it is the image of e_i+e_j under the inverse (or transposed inverse according to row convention) of the cyclic frame on W. If |v|=2b, the exact parity bias is
    E[(-1)^(1_A · v)] = (−1)^b binom(m,b)/binom(2m+1,2b).
To see it, swap the roles of the random m-set and the random 2b-set in the double count. The signed 2b coefficient then comes from (1−z)^m(1+z)^(m+1)=(1+z)(1−z²)^m. The magnitude is at most 1/n: the consecutive ratio in b is (2b+1)/(2m+1−2b), so the maximum for 1≤b≤m occurs at an endpoint and both endpoints give 1/n. A fixed pair therefore shares a fingerprint with probability at most ((1+1/n)/2)^r. With r=O(log n) the union bound over all pairs is less than one. The resulting legal fan bank can be checked using only the known cyclic frame before acquiring any unknown-tournament measurements.

Three errors are not asserted correctable at this size. The theorem isolates the difference between physical exact-valued and one-digit observers: the latter need a growing number of new directional marks even though both start with the same closed traces.
