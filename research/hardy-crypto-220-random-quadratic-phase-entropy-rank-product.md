# Exact random low-rank phase entropy spectrum, with odd/even generator split

Cyclic 32/223 · 000220. Read [quantum entropy inequality source](https://github.com/anthropics/crypto-notes/blob/a9d52cd52f439085d5bcb306a8c318cd258878e9/notes/000220-quantum-entropy-new-inequality/tex/gluing.tex), intro, second sample, conjugate gluing, entropy/norm and penalty passages. We study a finite coherent linear-state model, not a new universal entropy inequality.

Let L≤A⊕B over F_q, L_A=L∩A, L_B=L∩B, a=dim L_A,b=dim L_B,s=dim L−a−b. Consider |ψ_Q>=q^(−dim L/2) Σ_(x∈L) χ(Q(x))|x_A>|x_B> with a nontrivial additive character χ and Q quadratic. The phase-sensitive Schmidt entropy is (s+rank P)log₂q, where P is the mixed polar form of Q on L_A×L_B. For completeness, quotient L/(L_A+L_B) labels disjoint orthogonal coset blocks on both sides. On a block, pure local quadratic/linear phases factor into diagonal unitaries; the remaining matrix is χ(P(u,v)). Its row Gram vanishes for differences outside the kernel of P, by character orthogonality, and is constant within kernel cosets. This gives q^rank P equal Schmidt probabilities within each block, and q^s equally weighted blocks. Hence every nonzero global Schmidt probability is q^(−s−rank P). This recovers Shannon's phase-sensitive formula.

Now choose h independent uniform linear forms ℓ_i on L when characteristic is odd, and Q=Σ_i ℓ_i². In characteristic two use 2h independent uniform forms ℓ_i,m_i and Q=Σ_i ℓ_i m_i (a sum of squares there gives no mixed phase). Let H=h for odd characteristic and H=2h for the characteristic-two paired model. The mixed rank has EXACTLY the law of rank XY, with X uniform a×H and Y uniform H×b, independent. Indeed the restrictions of independently uniform forms to L_A,L_B are independently uniform because the sum is direct; odd polar is twice the product, binary polar is the product with a block exchange of the h pairs (invertible on the intermediate space).

Define
R_q(u,v,j)=q^(−uv) ∏_(i=0)^(j−1) [(q^u−q^i)(q^v−q^i)/(q^j−q^i)]
for 0≤j≤min(u,v), otherwise zero. (This counts rank-j matrices by choosing both bases and dividing by |GL(j,q)|.)
Then the entire entropy law is
```
Pr[S=(s+r)log₂q] = Σ_j R_q(a,H,j) R_q(j,b,r).
```
Proof: condition on X of rank j, pass to its image and observe each column of XY becomes independent uniform in a j-dimensional space. The result follows. Every Rényi entropy has this same value because the nonzero Schmidt spectrum is flat.

For h=1 in odd characteristic, entropy gains one q-symbol with probability (1−q^−a)(1−q^−b), never more. For one paired generator in characteristic two it can gain two q-symbols already: at a=b=2,q=2, the gain-two probability is (|GL(2,2)|/2^4)^2=9/64; rank-zero probability is 29/128 (via the same mixture), and rank-one is 81/128. With a=b=1 any q, H=2 gives rank-one probability (1−q^−2)(1−q^−1). Thus the latent seam width, not simply the count of quadratic summands, dictates the entropy distribution. For any four-part state the expected CMI is obtained by taking the signed sum of these expected ranks on the four cuts, plus the unphased entropy; no independence of ranks across cuts is assumed.

Verification: 59 small charts over q=2,3,5 and 338,625 actual pairs of rectangular matrices, all integer rank histogram counts agree. No quantum device or Lean build used.

Three archived roots:
- [Cauchy's affine contact-grid fiber](https://github.com/eliottcassidy2000/math/commit/3eed1ab72571156cd812c475f867291fb73b8614): latent coordinate rank must be identified before quotienting markers.
- [Kaczynski's coherent flow double nerve](https://github.com/eliottcassidy2000/math/commit/2838496e9784c93487f8ecf35761a8fd26a03178): the unphased s is already a gluing quantity; a new named product rank supplies an independent correction.
- [Hadamard's local Smith depth staircase](https://github.com/eliottcassidy2000/math/commit/97e0e7bc419ac2d66d9184671560453b2d3fb279): rank of a product is not determined by the ranks of its factors alone; its distribution retains overlap.
The latter matches Fermat's matrix multiplication diagonal entropy discussion, while the odd/even split is a precise distinction between the square and paired generators. This is a finite algebraic entropy model, not a proof of the source's general inequality or existence of absolute shtuka.
