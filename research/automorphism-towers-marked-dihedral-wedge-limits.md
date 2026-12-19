# Marked automorphism towers: the dihedral wedge has two different limit orders

Distinguish the abstract arrow G -> Aut(G) on isomorphism classes from the canonical conjugation map i_G:g -> conj_g. The latter can be a proper embedding or a noninjective map even when the isomorphism class is fixed. [Hamkins's theorem](https://arxiv.org/abs/math/9808014) concerns the transfinite conjugation system, with direct limits at limit stages. In particular it is not a proof that iteration on finite isomorphism classes eventually repeats.

## Marked affine charts

Use pairs (b,e) with product (b,e)(d,f)=(b+(-1)^e d,e+f mod 2), so that r=(1,0), s=(0,1). For the infinite dihedral group b is an integer. Its translations form the characteristic subgroup of elements with infinite order, together with the identity. Every automorphism takes r to r or r^(-1), and s to r^b s for unique b. This identifies Aut(D_infty) with D_infty. In that identification the conjugation map is exactly
```
F(b,e)=(2b,e).
```
Indeed conj_r is the automorphism s -> r^2 s, and conj_s inverts r and fixes s. All finite abstract stages are isomorphic, but every marked inclusion is proper. At stage omega the marked group is Z[1/2] semidirect C2, with the sign acting by negation. Its later stabilization, at omega+1, is classical; see [Thomas, section 1.4](https://sites.math.rutgers.edu/~sthomas/tower.pdf).

For D_8, take b modulo four and keep the sign e. The cyclic order-four subgroup is characteristic (it contains all elements of order four); its units are exactly +/-1. The same affine chart therefore identifies the full Aut(D_8) with D_8 and gives exactly F. Here F^2 kills every translation, whereas reflection parity survives forever. Thus every finite abstract stage is still D_8, but the limit of the canonical maps is C2, not D_8; then Aut(C2)=1. This is the elementary affine form of Hamkins's finite example.

## The dyadic wedge: finite resolution and infinite iteration do not commute

For each d>=2 put G_d=(Z/2^d Z) semidirect C2 and retain the same chart F_d. The sign-affine chart embeds in Aut(G_d), but for d>2 it is generally **only a subgroup**, because additional odd units are available. We are studying the specified marked rail, not asserting a formula for the full finite automorphism towers.

The kernel of F_d^j consists exactly of the translations b divisible by 2^max(d-j,0). After j steps there are 2^max(d-j,0) surviving translation addresses; the sign is unaffected. This is sharp and is read by division of the surviving even entries in the marked odd-table/affine wedge, rather than by the abstract group type. On each finite rail the colimit is C2. On the inverse-limit rail the rotation group is Z_2, the map is still doubling, and no nonzero translation dies. Therefore the natural comparison is the projection
```
colim_j lim_d (G_d,F_d) = Q_2 semidirect C2
          -> lim_d colim_j (G_d,F_d) = C2.
```
Indeed in the first order the stage-j address b embeds as 2^(-j)b in Q_2 and the increasing union is all of Q_2. In the second order fixation of d kills every translation after d steps. Reduction commutes with all F_d: the discrepancy comes from the unbounded wait d, not failure of any finite square to commute. This is the precise analogue of a finite carry that eventually vanishes at each fixed precision while the marked lift persists. It is not a Collatz descent or a construction of a nontrivial abstract automorphism cycle.

## Tournament transfer: keep the palette as well as its tiling

On G use the complete directed comparison table with the edge x -> y colored by x^(-1)y, and distinguish the identity root when needed. Allow the palette to be permuted coherently rather than merely preserving individual colors. If a permutation f of sites induces a palette permutation p, then f(x)^(-1)f(xg)=p(g). Taking x=1 gives f(g)=f(1)p(g); substituting back gives p(xg)=p(x)p(g). Conversely every left translation followed by a group automorphism has exactly this property. Thus the unrooted palette-permuting symmetry is Hol(G)=G semidirect Aut(G), the rooted one is Aut(G), and fixing the palette gives only translations. The colored triangle law c(x,y)c(y,z)=c(x,z) is what prevents independent relabeling of pairwise perspectives. Under simultaneous left/right multiplication the two translations combine to the rooted conjugation map, so this chart retains the actual arrow under iteration.

For an ordinary finite, undecorated tournament there can be no nonidentity involution: any transposed pair would have its arc reversed. Its automorphism group therefore has odd order. [Moon's representation theorem](https://doi.org/10.4153/CJM-1964-050-9) supplies the converse for abstract group realization, but does not encode the marked conjugation arrow. In particular the even dihedral examples cannot be reproduced by simply forgetting the two directions and converting our comparison table into one ordinary tournament. Also, only a hypothetical *centerful* finite cycle can have abstract period >1: once a stage is centerless, its successor is centerless and the canonical map is injective, so around a finite cycle of orders it is surjective at each stage. More generally each prime obeys the necessary cycle balance
```
sum v_p(|Out(G_i)|) = sum v_p(|Z(G_i)|),
```
since |Aut(G)|=|G||Out(G)|/|Z(G)|. This is a restriction, not a general exclusion of nontrivial abstract cycles.
