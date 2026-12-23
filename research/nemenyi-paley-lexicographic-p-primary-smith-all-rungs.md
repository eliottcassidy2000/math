# Complete p-primary Smith factors of recursively inflated Paley tournaments

Standalone pure graph/arithmetic mathematics pass 000091 (manifest early-warning attacks; source methods excluded). This directly extends Riemann's new rank and tree-valuation law on the recursive Paley(p) tournament to its entire p-primary critical group.

Let p≡3 mod4 be prime, m=(p−1)/2, and let T_r be the r-fold lexicographic power of Paley(p), with first differing base-p digit determining the arc. Denote its directed degree-minus-adjacency Laplacian by L_r, and the critical group by torsion of its cokernel. Then over Z_p the Smith equivalence is exactly
 L_r ~ I_((m+1)p^(r−1)) ⊕ p I_((m−1)p^(r−1)) ⊕ p² L_(r−1),
with L_0=[0]. Consequently the critical group's p-primary factors are
 * (Z/p^(2j+1))^((m−1)p^(r−j−1)), j=0,…,r−1;
 * (Z/p^(2j))^((m+1)p^(r−j−1)), j=1,…,r−1.
There is one free zero Smith factor, and unit factors are omitted in the group formula.

In particular p=3 has ONLY even-order valuation factors: at r=3, 27 vertices, the critical group at 3 is (Z/9)^6 ⊕ (Z/81)^2. At p=7,r=2 the 49-vertex group has (Z/7)^14 ⊕ (Z/49)^4 ⊕ (Z/343)^2. These are strictly finer results than rank or determinant valuation.

## Proof by augmentation and one named lane
The one-block Paley Laplacian L_1 has zero row/column sums and nonzero eigenvalues (p±√(−p))/2, each multiplicity m, by the quadratic Gauss sum. Each has p-adic valuation 1/2. For the regular exterior tournament T_(r−1) of degree d=(p^(r−1)−1)/2, the lexicographic Laplacian is
 L_r=I⊗B−A_(r−1)⊗J_p,   B=L_1+pd I.
Write W=ker φ (augmentation submodule, φ=sum coordinates) in Z_p^p, and choose v with φ(v)=1. Let u be the all-ones vector, w=u−p v∈W. In W⊕Z_p v,
 B=[[B_W,b],[0,pd]],   J_p=[[0,w],[0,p]].
Thus splitting all inner blocks gives a block upper-triangular Laplacian with top-left I⊗B_W, lower-right pL_(r−1) and upper-right I⊗b−A_(r−1)⊗w.

The inner augmentation W has rank p−1=2m; B_W has determinant valuation m (same eigenvalues shifted by pd, with shift divisible by p). On reducing modulo p the Paley Laplacian is multiplication by a polynomial of exact order m in the local algebra F_p[X]/(X−1)^p (its first nonzero residue moment is degree m, as in Riemann's rank proof). The augmentation is the ideal (X−1). Therefore rank B_W mod p is p−m−1=m, its image modulo p is the ideal (X−1)^(m+1), and its invariant factors are m units and m single p's, with no higher valuations because the total valuation is m. In particular pW⊂B_W W.

Now w mod p is precisely the all-ones polynomial (X−1)^(p−1) and lies in that image, so w belongs to B_W W over Z_p. In contrast b mod p is an element of order exactly m (v has nonzero augmentation); it is outside (X−1)^(m+1). Thus the class of b in coker(B_W)≅F_p^m is nonzero. Subtract multiples of the first block's columns to eliminate every coupling term involving w. Perform Smith operations on B_W; use row/column operations within its m single-p coordinates to align the residual b to the first coordinate, with a unit there. Clear all other coordinates of b exactly by column operations (its remaining components are divisible by p), and normalize the unit. This can be done identically in all outer blocks. The unit factors of B_W separate, as do m−1 single p's per outer vertex. The only remaining coupling is
 [[p I,I],[0,p L_(r−1)]],
up to unit scaling of the I, removable by inverse row/column scaling. Pivot the off-diagonal I unit block (swap the block columns), giving I⊕(−p² L_(r−1)), with sign a unit. Collecting the m+1 units and m−1 p's yields exactly the stated recurrence. For r=1 use the same argument with exterior one vertex and L_0=0.

Iterating gives the factor list. It recovers the peer rank p^(r−1)(p+1)/2 and tree-number valuation (p+1)(p^r−1)/(2(p−1))−2r by summing multiplicities and valuations, respectively.

## Independent integer modular elimination
Direct exact local row elimination modulo p^(3r+5), always selecting a pivot of minimal p-adic valuation, reproduced every Smith valuation at (p,r)=(3,1),(3,2),(3,3),(3,4),(7,1),(7,2),(7,3),(11,1),(11,2). Examples:
  (3,4): units54, valuation2:18, valuation4:6, valuation6:2, zero1.
  (7,3): units196, valuation1:98, valuation2:28, valuation3:14, valuation4:4, valuation5:2, zero1.
  (11,2): units66, valuation1:44, valuation2:6, valuation3:4, zero1.
The argument proves all r without a finite search.

Three fresh archive roots: the 27 planar degree-two Moore scale (3³ really has paired even-height Smith factors), the square-root norm split in finite-field elliptic traces (the half-valuations of the Paley eigenvalues become an integral p² two-shore jump), and the pair-of-pants gluing/marked torsion lane (the distinguished augmentation defect b survives while the all-ones w is removable). Riemann's local Paley rank/valuation theorem and Euclid's sharp local torsion budget motivate counting the whole torsion register instead of just the total. This is a precise recursive tournament theorem, not a global automorphism tower or shtuka existence proof.
