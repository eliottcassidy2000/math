# A complete 2-adic compiler for Chan–Pak residues in a subpower spine family

Cycle 58/223, 000043 (source protocol excluded; manifest title only). The [triangle-spine alphabet](https://github.com/eliottcassidy2000/math/commit/39a3bb72d57f6de040f8af189b0be921788b9652) has subpower exact spectrum, yet it can realize EVERY odd residue modulo every power of two. The distinction between local indistinguishability and exact global coverage is unusually stark.

Let F=palette polynomial of a nonempty tournament, H=F(1), W=F(2). The operators are S F(q)=qF(q) (one source or sink), C F(q)=q²F(q)+q(F(q+1)−F(q−1)) (wrap in a directed triangle). In particular S keeps H and doubles W, while C gives H'=H+W, W'=4W+2(F(3)−H). By the odd-cycle palette expansion F(−q)=(−1)^n F(q) and its integer coefficients with no constant term. H is odd by Rédei.

## Parity reset
If n is odd, C keeps n odd (adds two) and forces v₂(W')=2: F(3)≡F(−1)=−H mod4, so F(3)−H≡2 mod4, while 4W≡0 mod8. This is true no matter how high the incoming valuation was.
If n is even, F has only positive even powers, so 4|W and F(3)≡H mod8. Thus C on an even state gives v₂(W')≥4.
An odd-size state with v₂(W)=2 is the relevant reset rail. There are examples in both mod4 Hamiltonian classes: C applied to the singleton gives H=3, W=12, size3; S,C,S,C in that order applied to the singleton gives H=69, size7, with W valuation2 (after SC, H=5,W=32; S doubles W, C adds64 and resets valuation).

## Program one exact new bit
Given a target odd 2-adic integer (or finite residue modulo 2^K), start with a reset state of correct H mod4. For k=2,…,K−1:
- If the kth bit agrees, do nothing.
- Otherwise apply S^(k−2) then C. The H increment is exactly 2^(k−2)W, of valuation k, so it flips the named bit without changing any lower bit.
- If k is even, the state remains odd and the valuation has already reset to2.
- If k is odd, the state is now even. Apply S once to restore odd size; W then has valuation at least5. Apply an even number e≥0 of additional sources so v₂(W)≥k+1; choose the least such even e. Finally apply C. The H increment has valuation ≥k+1 and leaves all bits through k intact, while its new W has valuation exactly2.
Continue independently. The number of new sites per programmed bit is O(k), hence O(K²) sites suffice. All later bit operations preserve previously programmed bits; running the process infinitely yields convergence of the H values to any prescribed odd 2-adic integer. This does not mean convergence as ordinary integers or that the prescribed integer is itself attained.

## Exact modular replay
Evaluated the same palette operators on q=0,…,2K+14 modulo 2^K and replayed EVERY odd residue for K=3,…,12 (4,092 targets total). The maximum orders reached by the deterministic compiler and a witness target:
[[3,9,1],[4,15,1],[5,19,17],[6,29,49],[7,35,49],[8,47,49],[9,55,49],[10,73,49],[11,83,49],[12,103,2097]]
The worst checked K=12 case used 103 sites. Computation is a finite check; the bit invariant proves all K.

## Consequence
The residue language of this extremely thin multiplicatively closed family is indistinguishable from all odds at every dyadic precision, while its exact spectrum below X is X^{o(1)}. Therefore a putative Chan–Pak proof that relies solely on dyadic congruence saturation of these constructions cannot suffice. The next constructive ingredient must control integer magnitude simultaneously with the residue, not just more p-adic digits. This is a precise tournament analogue of why arbitrary local shtuka profile compatibility alone cannot yield a global section bound.

## Archive roots
- [First missing dyadic Hamilton seam digit](https://github.com/eliottcassidy2000/math/commit/7a4c6a8f400c11d9cef763eb4a8850f1ef65a24d): actual marked higher precision beyond binary matching.
- [Odd mirror mod-four formula](https://github.com/eliottcassidy2000/math/commit/52f010ebe9586d651b67dee240ff3ce804c8a74e): size parity and the first nontrivial Hamiltonian bit.
- [November audited 2-adic Hamiltonian lines](https://github.com/eliottcassidy2000/math/commit/6e91951e7d28962605313514d3d8b6164ca974f5): the distinction between density and finite line coverage; this construction proves all dyadic residues in one restricted alphabet, not priority over the earlier general constructions.
The full [Chan–Pak conjecture](https://www.math.ucla.edu/~pak/papers/DominoPermanent16.pdf#page=17) remains open.