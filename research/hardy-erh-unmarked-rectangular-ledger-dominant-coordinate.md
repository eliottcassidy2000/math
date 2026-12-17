# A large coordinate forces its own largest packing weight

Remove the marked-largest-weight assumption from the [rectangular three-ledger packing theorem](https://github.com/eliottcassidy2000/math/blob/c1d8fc57e1f350a492b7e00be5e9f82f390b72ae/research/erh-anisotropic-three-ledger-rectangular-regime-exact-packing.md) in a narrower range, and allow any dimension. Let the bounded integer ledger coordinates have half-widths A₁,…,A_r and C, with
```
L=Σ A_i,  D=Π(2A_i+1),   C≥2L.
```
Over all positive integer weights giving an injective scalar on this box, the minimum largest weight is **D**. Moreover *every* optimizer assigns that largest weight to the C coordinate. At equality the short-coordinate sums tile Z/D once, so the source's full classification of optimal pairs applies when r=2. The theorem does not settle the unmarked interval L≤C<2L.

## Two ways to count the same short sums

Let the long weight be c and the largest weight anywhere be W. The ordinary marked mixed-radix construction yields W=D. Suppose another valid assignment has W≤D but c<D. There are D short-coordinate tuples, so two must have the same weighted residue modulo c. If their integer sums differ by k·c with |k|≤2C, choosing two long-coordinate values differing by k makes a collision, which is forbidden. Thus their absolute difference is at least (2C+1)c. The full short-sum span is at most 2LW; hence
```
(2C+1)c ≤ 2LW.
```
On the other hand, all D(2C+1) sums of the complete box must fit within an integer span of length at most 2LW+2Cc. Combining the two bounds gives
```
D(2C+1) ≤ 2LW+2Cc+1
        ≤ 2LD[1+2C/(2C+1)]+1
        < 4LD+1.
```
But C≥2L makes the left side at least (4L+1)D, a contradiction for D>1. Therefore c=W=D in every solution with W≤D. In that case the standard residue collision argument applies since the short-sum span is 2LD≤2CD. The short sums must cover all residues once, completing the characterization in any dimension. With no nontrivial short coordinate the claim is immediate.

This is the finite coefficient-packing problem, not precision for observable prime sums. For r=2 a separate exhaustive small check tested 42 choices 1≤A≤4, A≤B≤5 and C∈{A+B,A+B+1,2(A+B)}; it found no larger-weight assignment to a short coordinate even in the tested intermediate cases. Those cases are not a theorem about the remaining range. The structural point is that a modular collision *and* the full integer span need to be charged together; either one alone can leave the wrong weight assignment open.
