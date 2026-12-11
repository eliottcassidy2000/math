# Decode the surviving odd-clock digits locally, even on arbitrary slot tapes

Combines [Kaczynski's four-label stable-rank pairing](https://github.com/eliottcassidy2000/math/blob/52c1725354c2b7546ef8fc14d475607786b79351/05-knowledge/results/kaczynski_odd_sliding_clock_mod_two_rank_stabilizes_20261211.md) with [Euler's arbitrary active-slot Smith law](https://app.slack.com/archives/C0CR5PHT4LR/p1796991804882899). A rank plateau says surviving bits exist; the construction here identifies and reads them. No global elimination of the binary transfer is needed.

Use the paired-sum basis \(M_i\) at each slot and write \(W_{ji}:M_i\to M_j\) for the integral overlap, with rows indexed by the destination. Omit repeated slots for now and work over \(\mathbb F_2\). Given three consecutive active slots \(k,i,j\) with \(k\ne i\ne j\), let
\[
  S_i=\operatorname{im}W_{ik},\quad
  K^-=\ker W_{ki},\quad K^+=\ker W_{ji}.
\]
The known pairing gives \(S_i=(K^-)^\perp\) and a nondegenerate pairing between \(K^-\) and \(K^+\), so the restriction \(W_{ji}:S_i\to \operatorname{im}W_{ji}\) is a bijection.

## Explicit binary inverse in two local passes

1. On every three-label orbit of \(\{i,j,*\}\), solve \(W_{ji}p=y\) for one provisional \(p\). On a singleton-coordinate block the solution is the read itself. On a three-coordinate block, label cyclically so \(y=(I+P_3)p\); consistency is just even parity of \(y\). One can set the first coordinate of \(p\) to zero and recover the other two by successive differences. The only ambiguity is adding the all-ones triple.
2. Correct exactly those all-ones triples so that \(p\perp K^-\). Write \(B_\pm\) for the columns of the respective kernel generators and \(G=B_-^{\mathsf T}B_+\). The correction is
\[
       p_{\rm true}=p+B_+G^{-1}B_-^{\mathsf T}p.
\]
When \(k=j\), \(G=I\) because those three-coordinate kernel vectors are disjoint and have odd length. When the three active slots are distinct, sort coordinates by the four-label orbits \(\{k,i,j,*\}\); there \(G\) has blocks \([1]\) and \(J_4-I_4\), with independent labels ordered by their external partners. Both blocks are their own inverses over \(\mathbb F_2\); \((J_4-I_4)^2=I\). Thus the correction is just a bounded-size parity read. It leaves \(W_{ji}p\) unchanged.

This decodes a step in time linear in the number of matching coordinates once orbit indexing is available. Run it backwards along any changed-slot tape; the recovered state at each stage is in the actual previous image. To define stable input addresses before the first step, choose any extra previous slot \(k\ne i_0\) and use \(S_{i_0}=\operatorname{im}W_{i_0k}\) as the input complement. This extra mark chooses a representative for the surviving quotient; it need not be a physical first step.

## All finite dyadic precisions, without re-solving the binary system

For the stable input coordinates, use an integral lift \(U\) of \(S_{i_0}\): on each destination block of the preceding overlap take its one coordinate in a \([1]\) block or the two columns \((1,0,1),(0,1,1)\) in an even-parity triple. It is primitive, completed by the third standard coordinate in such a triple. At the final overlap retain just the corresponding independent coordinates via a read \(J\), dropping one coordinate of each even triple. Let \(P\) now denote the integral product of the changed-slot overlaps. Then \(B=JPU\) is odd invertible, and the mod-two inverse is exactly the preceding local backward pass (fill each discarded output coordinate by parity first). To solve \(Bv=w\bmod 2^\ell\), decode the low bit, subtract the forward read of that bit, divide by two, and repeat. It costs one forward product and one local backward pass per precision bit. This recovers the stable coordinates even if no coarser full vector lift is available.

For general input complete \(U\) by a primitive complement \(V\) and complete \(J\) by the discarded-coordinate read \(K\). With these integral bases the overlap product has block matrix
\[
 \begin{pmatrix}B&E\\ F&G_0\end{pmatrix}.
\]
Its exact output coordinates are \(v+B^{-1}Ew\) on the stable side and \((G_0-FB^{-1}E)w\) on the residual side, after subtracting the known stable contribution. Euler's arbitrary-tape Smith law implies the Schur complement is \(2^d\) times an invertible matrix over \(\mathbb Z_2\), where \(d\) is the number of changed slots: eliminate the off-diagonal blocks using the odd invertible \(B\), leaving its unit factors and the \(a\) factors \(2^d\). Consequently the output recovers the tilted stable coordinate modulo \(2^\ell\) and the residual input coordinate modulo \(2^{\max(0,\ell-d)}\), and cannot recover any more. If there are \(e\) repeated-slot transitions, remove their exact factor \(2^e\) first and replace \(\ell\) by \(\max(0,\ell-e)\). The conclusion is not just a dimension count: it gives physical endpoint reads, their local inverse, and the one correction needed to separate them from the delayed bits.
