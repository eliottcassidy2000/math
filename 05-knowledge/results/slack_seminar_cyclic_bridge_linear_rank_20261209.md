# Cyclic mixed bridge rank: 20, not 68

Extend [Gauss's exact 68 two-sided deterministic profiles](slack_seminar_boolean_bridge_gluing_20261209.md) and the [rank-ten open-stream theorem](slack_seminar_bridge_optimal_state_rank_20261209.md). The cyclic functional itself has an intermediate exact size. If m≥1 deleted symbols are all required in the mixed bridge, and C(w) is the signed mixed score when w is read cyclically, then
\[
 {\rm rank}_{\mathbb Q}\,[C(uv)]_{u,v}=6\cdot2^m-4.
\]
The value at m=2 is **20**. This is a minimal rational linear symbol-update dimension for evaluating unmarked cyclic words, rather than a count of distinguishable deterministic merging profiles. The prefix–suffix factorization and row-space realization follow exactly as in the open-stream proof.

## Two marked segments

Let H=2^m and n=2H. An endpoint is (sign, mask). Define the skew matrix
\[
 B=\begin{pmatrix}0&Q\\-Q&0\end{pmatrix},\qquad
 Q_{R,S}=\mathbf1_{R\cup S=\mathcal C},
\]
where \(\mathcal C\) is the full mask. This is the bridge charge, with + first and − second giving +1. The OR matrix Q is invertible (complement one order to obtain Boolean inclusion).

A marked segment has first endpoint L (using its leading mask), last endpoint R (using its trailing mask), and internal score s. For the purpose of linear span, encode L,R by their one-hot vectors l,r. The marked features span
\[
 V=\{(l,r,s): \mathbf1^\top l=\mathbf1^\top r\},\quad \dim V=2n.
\]
Indeed every endpoint pair is available using a word with two marks, and s can be adjusted by inserting a closed score-one or score-minus-one excursion at an anchor without changing either end. Such excursions exist for m≥1, as one trip can have the full intervening mask and the other can have the empty mask.

Put \(M(l,r,s)=\mathbf1^\top l\). The marked–marked bilinear form is
\[
 K(v,v')=sM(v')+M(v)s'+r^\top B l'+(r')^\top B l .
\]
Write \(e=B^{-1}\mathbf1\); skew symmetry gives \(\mathbf1^\top e=0\). A radical vector must have M=0 (test s') and there must be \(\lambda\) with \(-Br+s\mathbf1=\lambda\mathbf1\) and \(Bl=-\lambda\mathbf1\) (the l',r' coefficients must annihilate the equal-mass hyperplane). Conversely those conditions suffice. Hence the two-dimensional radical is \(l=-\lambda e,\ r=(s-\lambda)e\), giving marked–marked rank \(2n-2=4H-2\).

## Anchorless segments

For an anchorless mask T the mixed marked–anchorless entry is a function \(\phi_T=s+(\sigma_R-\sigma_L)q_T/2\), with \(q_T=\mathbf1_{R_{\rm mask}\cup L_{\rm mask}\cup T=\mathcal C}\). The anchorless–anchorless block is zero.

A linear combination \(\sum c_T\phi_T\) is a linear function of the marked feature V exactly when \(c_T=0\) off T=full. To see necessity, subtract the term in s and use mixed differences: vary the first sign with first mask empty and then vary the last mask. Every additive function of the two endpoints gives zero, but the bridge term gives, up to sign, the difference of \(g(R)=\sum c_T \mathbf1_{R\cup T=\mathcal C}\). Thus g must be constant. The invertibility of Q, whose full-mask column is all ones, forces the assertion. Sufficiency for the full mask is direct. Hence the other H−1 mask functions extend V by H−1 independent coordinates on the space spanned by marked word profiles.

The full-mask unmarked row is already represented by an average of two marked profiles, with all four end masks full, both marks + for one profile and both − for the other, and scores zero. Against a marked profile this average is \(s+(\sigma_R-\sigma_L)/2\), exactly the full-mask unmarked row. Against an unmarked profile each of the two rows is itself zero. Hence the full-mask unmarked direction adds nothing.

After removing that row and column, choose the independent mask functions as additional coordinates on the marked span. The marked–marked block still factors through K on V. The H−1 unmarked masks pair each new coordinate with exactly one independent opposite direction and have zero self-block. Thus they add rank \(2(H-1)\). Summing yields \(4H-2+2H-2=6H-4\), as claimed.
