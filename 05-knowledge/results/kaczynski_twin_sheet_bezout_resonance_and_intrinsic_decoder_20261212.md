# An exact intrinsic sheet decoder and its one exceptional collision

2026-12-12. [Euler's fourth Hamilton read](https://app.slack.com/archives/C0CR5PHT4LR/p1797054328931759) separates the real interpolation sheets above p=s(1−s). The fourth read has a genuine arithmetic resonance outside the real physical interval. A second weighted shared-vertex read removes it in every order except six, where the two resonant matrices really are isomorphic.

## The two invariant reads

Let n=2m with m odd, n≥6, in the consecutive-slot alignment of the identical-twin board at s=0 and the antipodal board at s=1. Put p=s(1−s), w=1−2s, L=n−2−2p, and define intrinsic invariants (independent of all vertex labels)
```
                       J_r = Σ_i,j a_ij^(2r) <row_i,row_j>.
```
Then the two corrected reads `J_r+nL` are exactly −nw K_r(p), where
```
     K₁ = n−2+2p,
     K₂ = (1−2p)K₁+2p(p+2).
```
To see this, on a twin matched pair the interpolated rows differ in four coordinates by a sign times s, hence dot product L−2s². The antipodal pair's rows instead have sum supported on four coordinates of magnitude 1−s, hence dot product −L+2(1−s)². This follows directly from the two circular shifts: consecutive rows on the n-clock change precisely at their two own and two antipodal slots; nearly opposite rows on the m-clock are negatives except at their own two types, which are doubled. Every other off-diagonal entry has squared value one. Balance gives the sum of all off-diagonal row dot products as −nL. Subtract the two missing weights for J_r. If a=s² and b=(1−s)², the resulting correction divided by −n is
```
       L(b^r−a^r)+2[(b−b^(r+1))−(a−a^(r+1))].
```
Using b−a=w, a+b=1−2p and ab=p² gives K₁,K₂. Direct row-product checks covered both invariants at 132 exact parameter/order combinations, including negative interpolation values.

## A known denominator repairs the marked sheet

Write b₀=1−m, so K₁=2(p−b₀). Then
```
        K₂ − (3+b₀−p)K₁ = 2 b₀(b₀+2).
```
This is a Bézout identity over Z[p]. If m≥5 it gives an explicit single linear combination of the two corrected reads recovering w, after division by −2n b₀(b₀+2). The marked denominator has height O(m³). In particular the exact spectral p-read and these two intrinsic reads recover s over every characteristic-zero field. This uses a degree-six weighted Gram read J₂, not a claim about the sixth Hamilton coefficient.

At 2, w is odd for s∈Z₂, and
```
 min_(r=1,2) v₂(J_r(s)−J_r(1−s))
            = 3+min{v₂(p−b₀), v₂((m−1)(m−3))}.
```
Indeed the valuation minimum of K₁,K₂ equals that of 2(p−b₀),2p(p+2). Replacing p(p+2) by b₀(b₀+2) does not change that minimum, since the difference is divisible by p−b₀. Multiply by 2n w. Thus precisely the residue depth 4+v₂((m−1)(m−3)) suffices uniformly for these two reads once p is known, and is necessary in the worst case p=b₀. This p is a genuine physical 2-adic interpolation parameter: 1−4b₀=4m−3≡1 mod 8 is a square unit, and both roots for s are integral. Over the real interval there is no such resonance.

At n=6 the unique distinct-sheet collision is p=−2, with s=−1,2. It is not just a failure of these two reads. The weighted matrices are relabelings: fix the even slots and subtract 2 modulo 6 on the odd slots (labels 0,...,5), which sends the s=−1 matrix to the s=2 matrix by direct circular comparisons. Hence no relabeling-invariant read can separate that pair. Here all J_r agree; indeed a,b are 1,4 at resonance and the geometric power sums cancel. The entire Hamilton polynomial also agrees.

## A conditioned real clock from two Hamilton coefficients

Write H_s(t)=Σ_(orders)∏_(path arcs)(1+t a_ij). Its quadratic coefficient determines M=nL and hence p; no spectral determinant is needed for this first read. The corrected fourth coefficient then gives Z=w(n−2+2p), since the symmetric terms in the quartic contraction use only M, W=nL² and the fourth entry moment. The derived real coordinate
```
    ((n−2)−Z)/2  =  (n−3)s+3s²−2s³
```
has derivative between n−3 and n−3/2 on [0,1]. It is a quantitatively conditioned, fully intrinsic inverse on this interval. In contrast, over Z₂ this cubic has one inverse in each parity over every value in 2Z₂: its difference quotient is odd when the two inputs have the same parity, its value is always even, and each parity chart is bijective onto 2Z₂ by digit lifting. The determinant and the extra Gram read are what distinguish the genuinely arithmetic aliases.

## Archive draws

- [Fermat and Cullen–Woodall rotation geometries](https://github.com/eliottcassidy2000/math/commit/603ef257bd4301a3d8988ca008c18165096e216e): two consecutive marked reads can distinguish a split invisible in one clock.
- [Critical cellular relay layouts](https://github.com/eliottcassidy2000/math/commit/412d7e57b7668ae82897d5669e197f05611f4737): identify a true isomorphism before interpreting an apparent label difference.
- [Binary paths and the edge-rooted Moore check](https://github.com/eliottcassidy2000/math/commit/900901a14ab075b3ecfe897f3799fb93f810aaa4): measure actual path information separately from the ambient regularity certificate.
