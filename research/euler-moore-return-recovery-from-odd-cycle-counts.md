# Read the Moore pentagon return using pentagon counts and higher walk traces

The [residual spectrum](euler-moore-pentagon-nonflat-spectrum-return-recovery.md) and the [single spanning-tree integer](moore-pentagon-spanning-tree-count-return-partition.md) recover the full marked return partition at hypothetical degree 57. There is also a much smaller local certificate for its first layer. If f is the number of fixed sheets in the marked return, the residual graph R has exactly
```
36,383,149 − f
```
pentagons. Thus **one count of five-cycles detects flatness exactly**: flatness is equivalent to 36,383,094 residual pentagons. This count is not a claim that any profile occurs.

**Proof.** Write H for the adjacency of the boundary permutation cover of C5, and H0=A(C5) for its block-constant part. The adjacency D of R has 52 once, 7 with multiplicity 1454, −8 with multiplicity 1245, and the spectrum of −I−H on block-sum-zero vectors. For j≤5, the traces of H^j agree with the closed-walk counts on an infinite line at all its 275 vertices, except that each length-five boundary component contributes ten oriented walks in degree five. Thus the list of line counts is (1,0,2,0,6,0), the first six coefficients in the binomial trace calculation. The corresponding block-constant list uses 5 vertices and one extra length-five circuit. Therefore
```
tr(D^5)=52^5+1454·7^5−1245·8^5−270·51−10(f−1)
       =363,831,490−10f.
```
Here 51=1+binom(5,2)·2+binom(5,4)·6. The residual graph has girth at least five; its length-five closed walks must be genuine pentagons (a canceled backtrack would leave a length-three closed walk). Divide by ten. For Hoffman–Singleton the residual is four pentagons, not this degree-57 expression; the boundary Gram loses a subspace there.

**All cycles from one trace per multiple of five.** More generally put c_l equal to the number of length-l return cycles, so H consists of cycles of lengths 5l. Let a_j be binom(j,j/2) for even j and zero for odd j. For j=5l,
```
tr H^j = 275 a_j + Σ_(r≤l) 5r c_r Σ_(s≠0, |5rs|≤j, j+5rs even) binom(j,(j+5rs)/2).
```
Each summand counts one possible net winding on a cycle. The newest coefficient is 10l c_l; all older contributions are already known. The residual trace tr D^(5l) gives tr H^(5l) by binomial expansion of (−I−H)^(5l) after subtracting the previously determined pieces. All intermediate H traces below 5l are obtained from the same winding formula and the earlier c_r. This is a triangular reconstruction, using short ordinary closed walks first. The tree determinant is a different certificate: one number encodes all the lengths at once, whereas the trace read sees the first discrepancy at exactly its first available winding length.
