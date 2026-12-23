# Exact partition and analytic ranks for a linear-gated alternating tensor

Circular pass 49, directory 000211. Source intro states an all-field partition-rank versus analytic-rank theorem. We identify the exact ranks of the previous session's cubic-derivative tensor in all characteristics; no general rank theorem claimed.

Take finite field F_q, a vector space V with nonzero linear form ℓ, W=ker ℓ, and alternating bilinear form B on W of rank R. Choose e with ℓ(e)=1 and write V=F_q e⊕W. The trilinear alternating form
```
T((α,u),(β,v),(γ,w))=α B(v,w)−β B(u,w)+γ B(u,v)
```
is ℓ wedge B (signs automatically agree in characteristic 2). Then when R>0 its partition rank is exactly 3, and its analytic rank is
```
arank(T) = -log_q( q^-3 + (1-q^-3)q^-R ).
```
When R=0 both ranks vanish. In particular analytic rank tends to 3 as the underlying even rank grows, although the Gowers derivative's bias stays near q^-3, reflecting its fixed linear gate.

Bias proof: integrate over the third argument, retaining precisely pairs (α,u),(β,v) for which the third-slot functional vanishes. For α=β=0, this occurs iff B(u,v)=0, with probability q^-1+(1-q^-1)q^-R (u radical with probability q^-R). For any other fixed α,β it occurs iff αv−βu is radical; probability q^-R, since one coefficient is nonzero. This condition also implies B(u,v)=0 by alternation. Average the q² scalar pairs to get q^-3+(1-q^-3)q^-R.

Partition rank upper bound is the displayed sum of three slices. For the matching lower bound when R>0 choose u,v in W with B(u,v)!=0. On the 3-space spanned by e,u,v, T restricts to a nonzero multiple of the determinant alternating form on three arguments. A trilinear form of partition rank <=2 must vanish when each argument is restricted to a subspace of codimension c_i, sum c_i<=2: collect the individual linear factors in the three slots and impose their kernels. But any three subspaces of a 3-space with such total codimension admit linearly independent representatives. If one has codimension two, choose its nonzero vector and complete it using the other whole slots; if two have codimension one, choose independent vectors from those planes then finish in the whole slot; lesser codimensions are easier. Thus determinant cannot vanish identically there. Restriction cannot increase partition rank, proving equality 3.

For q=2,R=4 (tournament sizes 5,6), bias 23/128 gives analytic rank log₂(128/23), partition rank exactly 3. For R=2, all q the bias is q^-2+q^-3−q^-5, so even this elementary alternating 3-form has a nontrivial gap from partition rank. A linear gate has fixed partition price while the symplectic support can grow without bound. This is the precise sense in which the mixed gate is structurally more economical than carrying its full bilinear coefficient bank.

Archive: BSD rank-functional support boundary (rank versus actual support), hidden block Pascal phase rank (many windows share one underlying direction), cubic rank median descended diagonal lattice (canonical three-mark comparison). This extends both the earlier cubic score-fiber Gowers calculation and the peer score-parity Fourier chart bound to an exact all-field tensor pair of ranks.
