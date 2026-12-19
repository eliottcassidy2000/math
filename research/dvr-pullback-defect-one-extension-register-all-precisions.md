# One finite extension register controls all DVR pullback depths

The [two-pullback correction](https://github.com/eliottcassidy2000/absolute-shtuka/blob/6bab945297b7f95ba20c73220ecc4c2582ad39c9/research/heraclitus-two-pullback-clipped-defect-correction.md) subtracts a comparison image at each depth. It is enough to store a **single finite register**, with a separate precision for every named source direction. This calculation applies to ordinary finite free modules over a DVR, not to the abstract reduction model used in the cited Lean.

Let F:A→B and G:A→C, and H=G restricted to ker F. In Smith coordinates for F let the positive-rank columns have image π^(a_i)b_i, with b_i primitive coordinate vectors, allowing a_i=0. Write N=C/G(ker F). Store
```
u_i = [G(e_i)] in N / π^(a_i) N.
```
The complete joint cokernel extension is determined by these finitely many marked classes, and they give the correction at every depth h:
```
T_h = span of π^max(h−a_i,0) u_i inside N / π^h N.
```
Use any lifts of the u_i. Changing a lift changes the corresponding generator by an element of π^h N. In particular the relevant original G column needs no precision beyond its *own* a_i; a unit column for F needs none at all.

## Proof

Projection to B gives an exact sequence
`0 → N → coker(F,G) → coker F → 0`.
To build its middle term over N, adjoin the cokernel generators b_i and impose π^(a_i)b_i=−u_i; the extra free generators of coker F split. Replacing u_i by u_i+π^(a_i)z just changes the lift of b_i. Conversely, if maps of both endpoint modules are kept fixed, any extension carrying one lift to another can make only those changes. Thus the register classifies the **marked extensions**; it need not be distinguishable by unmarked length readings.

Identify D_h(M), the reduction defect, with the π^h-torsion of coker M by dividing the output of a raw kernel vector by π^h. The connecting map in the sequence for multiplication by π^h sends the named class π^max(a_i−h,0)b_i to −π^max(h−a_i,0)u_i in N/π^h N. Its image is exactly the correction T_h, proving the formula and the original clipped length identity simultaneously.

## Closed form for two constant windows

If F has only one nonsingular band π^a I_r and H has only the square band π^b I_s (with no free target part in N), view the cross block U in s×r matrices. Independent base changes in the a- and b-bands take U to rectangular Smith form without altering the two bands: apply an inverse change on the companion range or source to keep the scalar identity blocks. For each paired slot let c_i be its Smith exponent in U, treating a zero slot as infinity. The two joint exponents are
```
m_i = min(a,b,c_i),       a+b−m_i .
```
A 2×2 pair follows from the minimum entry valuation and the determinant; unmatched slots retain a or b. Thus the only cross-block information needed is its Smith exponents clipped at min(a,b). This is the equal-band lemma, not a claim that arbitrary mixed exponent lists can be aligned by an independent Smith reduction.

In the general case, the largest torsion exponent of the joint cokernel is at most max a_i plus the largest torsion exponent of N (read an empty maximum as zero). Indeed a torsion class maps to torsion killed by π^max a_i, and after that multiplication it lies in the injected torsion of N. The 2×2 unit mixed case attains the bound. This is a sharp finite final horizon for the clipped-length read, not a bound on the free rank or an assertion of Frobenius-compatible descent.
