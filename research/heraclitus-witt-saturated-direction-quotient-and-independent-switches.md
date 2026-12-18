# A quotient factors named contact routing on a linear Hamming shore

This extends [Hardy's two-direction switching-component formula](https://github.com/eliottcassidy2000/math/blob/b93ba5b61ac22d7ec48f0c430a4091d484e09bb5/research/hardy-split-witt-two-direction-switching-components.md). Fix the linear even extended Hamming shore H in the n=2^m cube, m>=3, with coordinates labelled by F_2^m. Thus a word's weight parity and the XOR of its occupied labels both vanish. Allow a nonempty set D of named contact directions, and let P=span(D-D) have rank r. Put b=n/2^r. The entire contact-load enumerator factors as the q-th power of a single block polynomial, where

    q = 2^(b+r-m-1).

For three named directions, two whole minimum switches away from the same reference direction coexist **if and only if** they occupy different quotient blocks. In Q8 none coexist in this model; in Q16 exactly 128 of the 256 ordered pairs of individual switches for the two named alternate directions coexist.

## Complete factorization, arbitrary allowed set

Write e_u for the coordinate word at u. Assign each x in H its chosen direction d(x) in D; its child is x+e_d(x). Different parents cannot give the same child, since H has minimum distance four. The children give an opposite full shore exactly when they have distance at least four. A conflict comes only from parents whose difference has weight four and includes both chosen, distinct directions. Conversely every opposite full shore with directions in D gives a unique assignment: each parent has exactly one neighbor in that shore, by its perfect parity covering property.

Let W be the subspace of H with even weight on every coordinate coset of P. A conflict at directions i,j uses a weight-four difference with labels i,j,u,v where i+j=u+v. Each pair lies inside a P-coset, so the parent difference belongs to W. Hence separate parent cosets of W in H never interact. Translation identifies all the labelled restriction problems without changing any directions. The even-on-each-coset condition leaves n-b free bits and the label XOR on that subspace takes values in P and surjects onto it (use a pair of coordinates in a single coset). Thus dim(W)=n-b-r and the index in H is q. The local polynomial is the sum of the monomials of legal assignments on one block; raising to q counts all opposite shores by named load. This is a factorization, not a closed formula for the unrestricted block polynomial.

These blocks are exactly the connected components of the union of all potential-conflict graphs for pairs in D. For fixed i,j the difference generators are the union of the fixed {i,j} pair with each other pair of labels parallel to i+j. Their span J_(i+j) is the space of unions of an even number of such parallel pairs. Pick a basis for P from differences in D. Modulo their J-spaces, any pair of coordinates parallel to a basis vector has the same class, independent of the pair's location. Any even word on each P-coset is a sum of pairs within cosets; split each pair along a basis path. If the word belongs to H, the total multiplicity of each basis direction is even since its label XOR is zero. So its class vanishes modulo the chosen J-spaces, proving the claimed minimal geometric decomposition of the union graph. Exact equality here concerns connected components of potential interactions, not a claim of algebraic irreducibility of the enumerator.

## Exact subfamily: compose whole minimum switches

Take D={i,j,k}. A standalone minimum switch i -> j toggles all parents in one coset of J_(i+j): the potential-conflict components for that pair are exactly these cosets, each of size s=2^(n/2-1). Similarly for i -> k. Their two subspaces sum to W by the preceding basis proof. Consequently two proposed switch supports in the same W-coset intersect, and cannot be assigned their two directions simultaneously. In different blocks they are disjoint and there is no cross-conflict. Any number of switches can be composed under that rule. Inside one block use one alternate type at a time, or neither. With M=2^(n/4-1) switches of each type per block, the exact named-load polynomial *for this subfamily* is

    [ (X_i^s+X_j^s)^M + (X_i^s+X_k^s)^M - X_i^(s*M) ]^q.

In particular the coefficient for one minimum switch of each type is q(q-1)M^2. This makes block location decisive even though the two switches have identical size. For n=16, q=2, M=8, s=128; the 128 compatible pairs produce distinct shores with named loads (1792,128,128).

## Direct replay

For n=8,16 enumerate H by scanning even binary words of label XOR zero. With (i,j,k)=(0,1,2), form J_v by filtering H to words invariant under label shift by v. Enumerate all coset representatives of J_1 and J_2 by greedily removing the full coset of the next uncovered word. For each pair reject intersecting supports; otherwise form all children by flipping bit 1 on the first support, bit 2 on the second, and bit 0 elsewhere. Reject any child collision or child pair at distance two. Test that acceptance is equivalent to a representative XOR outside J_1+J_2. The exact counts are 0 of 4 and 128 of 256 respectively. At n=16 two choices of W-block and eight choices of support of each type in its assigned block explain the latter count. The proof does not classify nonlinear fixed shores or general three-direction configurations formed by partial switches.

## Dictionary

The coordinate quotient of labels by P yields the observable syndrome: record the parity in each coset. The allowed direction set defines the invisible subspace W. Equal syndromes mean precisely that parent words belong to the same interaction block, but do not determine the physical direction choices inside. This is a finite diagnostic of the same difference between a numerical readout and actual matched transport found in the [archive's named routing cycle test](https://github.com/eliottcassidy2000/abstract-structures/blob/377fdf4650db1f6c85b15e9a6a7c2a0a33e68bed/abstract-concepts/split-witt-doubling-named-contact-routing-cycle-space.md); no arithmetic gluing follows.
