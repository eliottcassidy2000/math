# All-order nested-grid jet convolution: arbitrary deficits and exact asymptotic shelves

Session 116. [Pinned source heading only](https://github.com/anthropics/crypto-notes/blob/a9d52cd52f439085d5bcb306a8c318cd258878e9/notes/000116-spn-prp-from-lpn/README.md). Independent algebraic geometry.

The previous two-order compiler now extends to ANY finite number of nested masks, with no Ferrers requirement. This gives an exact finite linear-algebra reduction and sharp qualitative shelf behavior without computing the original high-multiplicity point conditions.

Take transverse a×b grid base multiplicity r≥0. At each point P prescribe extra order e_P∈{0,…,e}; nested masks are S_q={P:e_P>q}, q=0,…,e−1. Let A,B be the complete line products, local parameters at every crossing in a fixed affine chart. For a coefficient degree ℓ, let W_ℓ be the image of degree-ℓ forms under their truncated Taylor expansions at every P∈S₀, in A,B through total order e_P−1. W_ℓ=0 when ℓ<0. This space is independent of base multiplicity r.

As before d_j=rb+j(a−b), ℓ_j=D−d_j. Every base section has some representation F=Σ_{j=0}^r A^j B^(r−j) f_j, f_j of degree ℓ_j. For q=0,…,e−1 and u=0,…,q define C_(q,u): W→E_q as the vector of coefficient of A^u B^(q−u) at sites S_q. Then the exact penalty relative to I^r=(A,B)^r is the rank of

⊕_{j=0}^r W_(ℓ_j) → ⊕_{q=0}^{e−1} E_q^(r+q+1),

with each output indexed by (q,k), 0≤k≤r+q, given by Σ_{u=0}^q C_(q,u)(w_(k−u)), out-of-range terms zero.

Indeed this is exactly the coefficient of order r+q, A-exponent k, in the section's Taylor jet at each affected point. The generator representation surjects onto the pure-grid degree-D section space, so the rank of its composed jet map equals the actual count of independent additional point conditions. All syzygies are automatically in the kernel. This is a finite width-e convolution of ordinary polynomial jet spaces, not an approximation by separately counted local ranks.

## Unequal grids: stabilization

For a>b and fixed base slack s=D−rb≥0, ℓ_j=s−j(a−b). Only j≤floor(s/(a−b)) contribute. Once r is at least that bound, every child coefficient of every order q has appeared, and subsequent r increases merely add zeros to the transport matrix. The pure-grid dimension also stabilizes by the same bound. Therefore the actual arbitrary nested-mask shelf stabilizes for ALL finite e, not only e=2. To translate from nominal multiplicity m with deficits at most e, set r=m−e and replace slack with s+eb.

## Balanced grids: polynomial minimal indices

For a=b and fixed s, all W_(ℓ_j) equal W_s. Encode exponent index by z and define the polynomial matrix from W_s to ⊕ E_q,
P(z)= vertical stack over q of Σ_(u=0)^q z^u C_(q,u).
It has degree ≤e−1. The convolution above is exactly multiplication by P on W_s-polynomials of degree ≤r (in each output block its degree is automatically ≤r+q).

Let w=dim W_s and let ε_i be the degrees of a polynomial kernel basis with independent leading vectors, as in 115. Then the exact penalty is

(r+1)w−Σ_i max(r−ε_i+1,0).

Every ε_i≤(e−1)rank_{C(z)} P: invert a rank-size minor and use its determinant to clear denominators in the rational free-variable kernel vectors; by degree bounds all resulting vectors have degree at most (e−1)rank. They span over C(z), so predictable degree for a reduced basis proves the claim. Thus every balanced shelf is eventually affine in r after a finite explicitly bounded transient. These are exact dimensions, with dependence on actual geometry confined to the small Taylor matrices W and P.

## Connections

The user's Rule90 overlapping Sierpiński cones are now literal arbitrary-width coefficient convolutions in A,B, rather than a two-row parity observation. Zeckendorf Ferrers layers choose the output mask S_q; the 1/8 wedge or square-sum first-hit geometry corresponds to activation of the kernel basis indices. The peer's nested-mask jet question extends to all orders, with a finite local-to-global price paid by polynomial minimal indices. This is an actual global section count algorithm and an asymptotic stabilization theorem, not a proof of prime-adjacency or absolute shtuka.
