# One step consumes every split central coordinate

Use the hypotheses and notation of the [split central-register relay](https://github.com/eliottcassidy2000/math/blob/a678d96788c18d0b5030925e2db5b95db2885a75/research/weil-automorphism-tower-split-central-registers-and-shear-obstruction.md): (H=A\times L), where (A=\mathbf F_p^k) with (k\ge1), and (0\ne B=Z(L)\subseteq L'L^p) is elementary abelian of exponent (p). For every (r\ge1) the variable ordinary-successor group (J=F_r(H)=Z(H)^r\rtimes\operatorname{Aut}(H)) has
[
 Z(J)\subseteq J'.
]
In particular it has **no nontrivial central elementary direct factor**. This is stronger than the independence of the next center rank from (k), but it does not imply that the center is trivial or bound the height of later rungs.

Indeed the exact port gives central translations in ((B^{\operatorname{Aut}(L)})^r) and the central displacement channel \\(\operatorname{Hom}_{\operatorname{Aut}(L)}(W,B)\\), where (W=L/(L'L^p)). For the translation channel choose (a\ne0) in the split factor and a graph shear (u:A\to B) with (u(a)=b). Its commutator with the translation (a) on one copy of (Z(H)) is translation by (b) on that copy, up to sign. Thus all of (B^r) is already in (J'). For the displacement channel, every rank-one map (W\to B) factors as (uv) through (A). It is the commutator of the two graph shears in (\operatorname{Aut}(H)). These maps generate all of (\operatorname{Hom}(W,B)), so every central displacement is in (J') too. The two arguments do not assume any direct factor of the next rung remains marked.

The construction does not merely discard the free register size: it uses a free vector to make all surviving central directions commutators. If a halting compiler relies on refreshing a split register each time, it must generate a fresh split component from a later nonsplit stage (or depart from this augmented ordinary factorization). The conclusion holds for the full ordinary successor when the extra carrier is centerless and the ordinary step is the direct product described in the port paper.
