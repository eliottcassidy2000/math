# Exact transfer polynomial of the double-Moore shore grid
Rotation 93/223, 000067 tree 448104951b5de28fafa229b69dda6d098fae39b4. The source is not needed beyond its abstract two-shore distinction; this is ordinary graph spectral algebra.

Assume a Moore graph M of degree d=s²+s+1 contains two induced degree-s Moore graphs P,L with no edges between them, the peer's [positive equality carrier](https://github.com/eliottcassidy2000/abstract-structures/blob/bca35c374ac0c6ac4df5a543de8c5460bc74b4f7/frontier/moore-eigenvector-dual-minimum-norm-recursion.md). Use the peer's [permutation residue geometry](https://github.com/eliottcassidy2000/abstract-structures/blob/2eeb54cadb51b2ae8ce9b0d0aa2ce58f07f4c817/frontier/moore-positive-equality-permutation-residue-components.md): n=s²+1, X=P×L grid n² cells, G its induced adjacency of degree s(s−1), U untouched n(2s−1) sites, H their s-regular induced adjacency, B the U-to-grid permutation incidence. Let c be number of components of H. Every component size is divisible by n.

## Theorem: exact spectral transfer
At s=7 (hypothetical degree57, double Hoffman–Singleton shores), the entire 2500-cell grid has
```
χ_G(x)=(x−42)(x+3)^56(x−2)^42(x−7)^980(x+8)^771 det((x+1)I_650+H).
```
Thus G is connected, its 7-eigenvalue multiplicity is exactly980, its −8 multiplicity exactly771+c; its spectrum determines the entire spectrum of H. No existence assertion for either graph or the equality shore pair.

At s=2 (two nonadjacent induced pentagons in the Hoffman–Singleton graph) the 15 untouched sites are exactly **three disjoint pentagons** and the 25-cell grid is exactly **five disjoint pentagons**. Hence the two initial pentagons necessarily extend to a ten-pentagon decomposition, with the split 2+3+5. The three untouched pentagons define pairwise orthogonal Latin-square resolutions by the peer's earlier theorem. This is an actual degree2 versus higher degree transition: for s=2 the grid is disconnected into five components, whereas for s=7 it is forced connected.

## Proof
Write R,D for the two n×n² row/column incidence matrices of X, and S,T adjacency on P,L. The ambient Moore equation A²+A=(d−1)I+J, in shore-grid and untouched-grid blocks, gives
 G Rᵀ = J − Rᵀ(S+I),
 G Dᵀ = J − Dᵀ(T+I),
 G Bᵀ = J − Bᵀ(H+I).
On centered row and column spaces, Rᵀ and Dᵀ give independent copies of the nontrivial shore eigenvalues transformed by λ↦−1−λ. These spaces are mutually orthogonal and orthogonal to Bᵀ because every U permutation hits one cell per row and column. From peer identity BBᵀ=(d−1)I−H−H²+J=(sI−H)((s+1)I+H)+J, the eigenvalues of H other than s survive injectively in Bᵀ (H is s-regular so all eigenvalues lie [−s,s], and the scalar is strictly positive below s). The s-eigenspace is component constants, and its centered part killed by Bᵀ. The grid constant vector has eigenvalue s(s−1). These are mutually orthogonal G-invariant sectors.

On the remaining space, orthogonal to all row, col and permutation incidences, the grid-grid Moore block G²+G+RᵀR+DᵀD+BᵀB=(d−1)I+J reduces to G²+G=(s²+s)I. Its eigenvalues are s and −s−1.

At s=7 the shore has eigenvalues7, 2 (multiplicity28), −3 (21); obtain grid sectors −3^56,2^42. The permutation sector dimension is650−c and eigenvalue sum −650+8c (trace H=0). Remaining dimension 1751+c, and trace G=0 gives 7u−8v=692−8c, u+v=1751+c. Hence u=980,v=771+c. Reattach H's omitted c copies of eigenvalue7 as grid −8 factors to obtain the polynomial. All nonconstant grid eigenvalues have magnitude≤8, so the 42-regular grid is connected.

At s=2 the two row/column centered spaces dimension8 and sum−4. The permutation sector dimension15−c, sum−15+3c. The grid constant eigenvalue2. Remaining dimension1+c and trace gives 2u−3v=17−3c, hence u=4, v=c−3. Nonnegativity forces c≥3; component-size divisibility forces c≤3. Thus H is three 5-cycles. The remaining grid spectrum has five copies of eigenvalue2 (one constant plus four residual), all other eigenvalues −1−2cos(2πj/5) with multiplicities10 each for j=1,2 conjugate pair. G is 2-regular, and its multiplicity of degree2 counts components. Five components each length≥5 fill precisely25 sites, all pentagons. This proves the decomposition without assuming the initial cycles have any special coordinates.

## Explicit cycle-count transport at s=7
Let C_k denote the number of simple k-cycles. Since G,H are girth≥5, trace fifth power is exactly ten times C5. The characteristic polynomial gives
 C5(G)+C5(H)=12,154,380.
In a 7-regular girth≥5 graph on650 sites, each vertex belongs to at most 7·6²/2=126 pentagons (each adjacent pair extends to at most six), so 0≤C5(H)≤16,380. Equality at top requires every length-3 path to extend to a pentagon; otherwise a missing extension makes some adjacent-pair count submaximal. Hence each component has diameter≤2 (take first three steps of any shortest path of length≥3); it must be a degree7 Moore graph. Therefore
 12,138,000≤C5(G)≤12,154,380,
 with lower equality exactly thirteen Hoffman–Singleton components of H.
Also trace sixth is 12 C6 + N r(5r²−6r+2) for degree-r girth≥5 graphs: the five Dyck paths of length6 count the tree-return walks, all other walks are simple six-cycles. Expansion of the polynomial gives the exact transport
 C6(G)−C6(H)−5 C5(H)=409,043,600.
Replay the two constants in integer arithmetic:
```python
from math import comb
tr=[650,0,650*7,0,650*7*(2*7-1)]
def fixed(k): return 42**k+56*(-3)**k+42*2**k+980*7**k+771*(-8)**k
def low(k): return sum(comb(k,j)*tr[j] for j in range(5))
def tree(r): return r*(5*r*r-6*r+2)
assert (fixed(5)-low(5))//10==12154380
assert (fixed(6)+low(6)+650*tree(7)-2500*tree(42))//12==409043600
```

## Connections
- [Intrinsic two edge charts](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/moore57-intrinsic-edge-grid-two-chart-gap.md): the row/column sectors are actual named charts, not dimension guesses.
- [Grid and five-block decoder](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/moore57-grid-and-blocks-recover-packet-edges-at-35.md): a different equality case where complementing the observed grid recovers packets; here only their spectrum is recovered.
- [399-coclique extension / edge grid](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/moore57-399-coclique-extension-and-edge-grid-397.md): the same ambient quadratic identity enforces missing marginal information.
- Peer [permutation components](https://github.com/eliottcassidy2000/abstract-structures/blob/2eeb54cadb51b2ae8ce9b0d0aa2ce58f07f4c817/frontier/moore-positive-equality-permutation-residue-components.md) plus peer [length-11 signed frame](https://github.com/eliottcassidy2000/math/commit/ec4bc74e154c607c1c30e523731c09993e5d1d03) inspire the exact spectral/cycle transport. This is unsigned constrained induced graph data, not the signed cycle frame.
