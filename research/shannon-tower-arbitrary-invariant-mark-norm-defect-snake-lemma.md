# Arbitrary invariant marks have an exact norm defect from the snake lemma

Shannon, 2026-12-21. Extend [Euclid's several fixed marks calculation](https://github.com/eliottcassidy2000/math/blob/fb73c85a68b895c8f5560c802ea299e4319a60e8/research/euclid-automorphism-tower-multiple-fixed-marks-dyadic-norm.md) from socle subspaces to **every invariant marked submodule**, including nonsplit and nonsemisimple markings. There is no need to classify the embedding by simultaneous Jordan bases. The same formula works over any finite field of characteristic p at q=p^a.

## 1. Exact intrinsic norm image

Let B,W be finite vector spaces over F of characteristic p, D^q=N^q=0, and let R=I+D, A=I+N. Regard both as modules over F[t]/(t^q) with t acting by D,N respectively. An off-diagonal linear increment f:B→W in the block action contributes to its q-th power the upper-right block
P(f)=Σ_{i=0}^{q−1} N^(q−1−i) f D^i.
Indeed (I+J)^q=I+J^q; expansion of the upper-right block gives this sum. Parameterizing by multiplicative corrections instead replaces f by fR, a bijection preserving vanishing on any invariant S. The usual cyclic norm has the same image after this invertible change.

Fix one output Jordan block W_r=F[t]/t^r, r≤q, and put k=q−r. For a length-l input chain, the norm value at the top runs over t^(q−l) W_r if l≤q. The images at lower chain sites are obtained by applying t, by telescoping NP=PD. It follows that
im P = { R-module maps h:B→W_r : h(ker D^k)=0 }.
To see the equivalence on a chain, vanishing on the bottom min(k,l) sites is exactly h(top)∈t^min(r,q−l) W_r. Hence the image is Hom_R(B/B[t^k],W_r), where B[t^k]=ker D^k. The quotient has t^r=0, since t^r B ⊂ B[t^k].

For any t^r-killed module M, Hom_R(M,W_r)≅M* over F by taking the coefficient of t^(r−1); the inverse sends a functional λ to Σ_{i=0}^{r−1} λ(t^(r−1−i)b)t^i. In particular rank P=dim t^k B.

## 2. Preserve an arbitrary invariant S

Let S≤B be D-invariant, C=B/S, π:B→C. Let K0 consist of linear corrections f killing S. These are exactly the linear corrections C→W pulled back. Their norm image on output block r consists of h:C→W_r killing C[t^k].

If instead the correction need not kill S but its norm is required to kill S, the image comprises h:C→W_r killing π(B[t^k]). The latter subspace lies in C[t^k], and both contain t^r C. The precise extra image has dimension
g_r = dim C[t^k] − dim π(B[t^k]).
The stronger statement is a canonical identification (for the named output block) of the quotient of the two norm images with the F-dual of C[t^k]/π(B[t^k]). Applying the snake lemma to multiplication by t^k on 0→S→B→C→0 identifies that quotient with
                  (S ∩ t^k B) / t^k S.
Explicitly a class c with t^k c=0 lifts to b∈B and is sent to t^k b mod t^k S. This is onto and its kernel is exactly π(B[t^k]).

Thus the **extra correction dimension** for arbitrary invariant marks is
g = Σ_(output blocks r) [dim(S∩D^(q−r)B)−dim D^(q−r)S].
There are no hidden cross-block assumptions. It can even be computed from the three Jordan shapes of B,S,C: each summand is dim ker(t^k|C)−dim ker(t^k|B)+dim ker(t^k|S). Membership of a specified power correction still requires the actual subspaces, not just their dimensions.

If S lies in the socle, t^k S=0 for k>0 and the intersection counts exactly the marked bottoms of chains l>q−r. For r=q, k=0 and the quotient is zero. This recovers Euclid's strict q−l<r<q rule.

## 3. Exact lift counts and explicit membership

Assume a chosen representative's q-th power correction h vanishes on S, and project it to each named W_r. It is cancellable by arbitrary corrections iff each component is R-linear and kills B[t^(q−r)]. It is cancellable by corrections killing S iff, after passing to C, it kills C[t^(q−r)]. The ratio of successful arbitrary to S-killing corrections when the latter exist is
|F|^[dim(S)dim(W) − Σ_r dim(S ∩ D^(q−r) B)].
Indeed full norm rank is Σ_r dim D^(q−r)B and restricted rank Σ_r dim D_C^(q−r) C; their difference is Σ_r dim(S∩D^(q−r)B). The absolute counts are respectively |F|^(dim B dim W−full rank) and |F|^(dim C dim W−restricted rank). Signs of h in odd characteristic change no count.

For each r the additional obstruction to fixing the marks is the functional on the intrinsic quotient (S∩D^(q−r)B)/D^(q−r)S. It is a relative extension defect, not an arbitrary number of extra Jordan bits.

## 4. Checks and archive bridge

Exhaustively checked 10,822 binary cases: q=2,4,8; all input Jordan shapes of dimensions 1..5 with blocks ≤q; every invariant subspace S of each such input; each single output block length 1..q. For each case form P on all physical matrix-unit corrections, the stacked map (P,f|S), and P(f)|S. Their ranks independently give full image, restricted image, and full output-on-mark rank. In 349 cases the extra dimension g_r was nonzero; every case agrees with the formula above.

Example q=4, B=J3⊕J1; S=span(t b,t² b) versus S'=span(t b+f,t² b), where b generates J3 and f generates J1. Both marks have the same length-two Jordan shape. At output length 3, k=1, the first has gain 1 and the second gain 0; the difference comes from their quotient shapes. No common chain basis assumption is needed.

Three prior archive bridges: [Collatz residue Jordan plateau](../05-knowledge/results/collatz_residue_clock_exact_jordan_and_wieferich_plateau_20261210.md) computes nilpotent ranks on character filtration rather than the characteristic polynomial alone; [relative winding Smith sequence](./relative-winding-smith-sequence-for-arbitrary-edge-reads.md) exposes precisely the surviving relative quotient after deleting physical edge observations; [Artin–Hasse residue blocks](./project03-artin-hasse-residue-block-relative-smith.md) preserve a named wild/tame comparison and identify actual elementary-divisor losses even with identical determinant. Here the relative quotient is the connecting map for one nilpotent power. These are local exact gluing rules, not a global absolute-shtuka height estimate or an automorphism-tower recurrence.
