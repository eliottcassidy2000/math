# Orbit-distance Gram wall on three-mark cyclic masks (pass 142)

Directory 000081: operational technology excluded; independent mathematics, shifting from periodic Helly geometry to real Gram positivity. Motivated directly by Gauss's [integral image-metric positivity wall](https://github.com/eliottcassidy2000/math/commit/11b7d924bbd1790e365a1ba4a88fa73cdb02239d). We find a distinct sharp wall for the quotient metric induced by real Hamming distance on concrete cyclic tournament color masks.

Take odd q>=51, m>=7 with 2(4m−3)<q (m=7 works for q>=51), and the masks

    S_(a,b) = {0,a,a+b} in Z/q,
    m<=a<b<=2m−1.

Give two masks orbit distance D=min_shift |S symmetric_difference (T+shift)|. Every mask is a different cyclic orbit: its largest circular gap is q−a−b>q/2, so the two shorter ordered successive gaps are recoverable after cutting there. Distinct orbits align at least one mark. They align two iff their sets of unoriented differences {a,b,a+b} share a label, and cannot align all three. Thus distance is 2 for such a pair and 4 otherwise.

Let B be 0/1 incidence matrix of the triples of difference labels, rows indexed by masks. All three labels distinct; two rows share at most one label. Indeed the two small labels determine the high one, and a high label with one low determines the other low. Write A=B B^T−3I, the 0/1 overlap adjacency. All-ones is in B's column span since every row has three entries. The number of rows binom(m,2)>3m−3 (for m>=7), an upper bound on number of distinct labels, hence ker B^T is nontrivial, orthogonal to ones.

For s>=0 put t=exp(−2s), K_s(S,T)=exp(−s D(S,T)). Its entire Gram matrix is

    K_s = (1−t)[(1−2t)I + t B B^T] + t² J.

At s=0 it is J (PSD). For 0<t<=1/2 every term is PSD, and strictly positive definite for 0<t<1/2. For 1/2<t<1 every nonzero vector in ker B^T has negative quadratic form (1−t)(1−2t)||v||². Thus exact positivity locus is {0} union [ln2/2,infinity), strict beyond ln2/2. Negative s violates the two-point principal minor. This is a finite explicit metric from ordinary cyclic mask isomorphisms (not an assumed association scheme). In the smallest case m7 there are21 mask types, at most18 difference columns; the first Gram wall is detected by the missing higher joint relation rather than by the individual pair-distance triangle inequalities.

## Comparison
For unquotiented binary words the exp(−s Hamming distance) kernel is PSD for all s>=0 by tensor product of the 2x2 kernel. Averaging over rotations also preserves positivity (orthogonal projection onto invariant feature space); taking the BEST alignment instead does not, precisely as shown above. Thus orbit metrics and invariant averaged features are mathematically different objects. To retain both quotient and positivity one may transport the full incidence feature B together with the nonnegative correction regime, rather than equating best match with an inner product.

## Three archive roots
- [CRT second blind support](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/crt-margin-blind-second-support-and-parity-gap.md): different joint relations with same marginal statistics.
- [Balanced-clock spectral deletion guarantee](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/balanced-clock-spectral-compression-deletion-guarantee.md): retain projector on actual component, rather than all pairwise signs.
- [Adaptive shared fault account](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/adaptive-interval-agreement-and-shared-fault-accounts.md): named common direction survives two branches.

This matches the user's absolute-shtuka comparison philosophy only as an exact local finite model: positivity of all pointwise match scores does not guarantee a positive Gram pairing, and a full marked incidence kernel reveals the missing term. It does not claim a global arithmetic intersection surface or a proof of RH.
