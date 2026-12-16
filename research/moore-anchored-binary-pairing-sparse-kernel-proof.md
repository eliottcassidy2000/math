# Sparse-kernel proof for the anchored binary pairing

This gives a short uniqueness proof for the [single-anchor decoder](https://github.com/eliottcassidy2000/math/blob/991f5b82b6275197c70ddb1bfaa3c6be1ae57a03/research/moore57-single-anchor-binary-plaquette-decoder.md), valid already for every m-by-m matching grid with m>=13, without imposing the Moore quadratic identity.

Take two labeled matching-grid adjacency matrices H,H' with the same binary anchored plaquette table. Put D=H-H' over F2. Each off-diagonal row block D_ik has at most two nonzeros per row and per column; diagonal blocks vanish. Keeping the column addresses and varying the two row plaquette legs shows that every block
`T_ik=D_ik+D_i0+D_0k`
vanishes bilinearly on the zero-sum column space. Thus T_ik(a,b)=alpha(a)+beta(b): the vanishing mixed differences with the column anchor are exactly that identity. Each row and column of T_ik has at most six nonzeros. Any two rows of an additive matrix differ by a constant word; here their difference has at most twelve nonzeros. Since m>=13, they must coincide. The column sparsity then forces T_ik=0.

Putting i=k gives D_i0=D_0i under the fixed column labels. Fix any two column labels a,b and put f_i=D_i0(a,b); then D_ik(a,b)=f_i+f_k. By the matching constraint in the *other* axis, for each i at most two of those entries are nonzero as k varies. If f took both binary values, each of its two classes would therefore have at most two members, impossible for m>=13. Thus f is constant, and since f_0=0 every D block vanishes.

Every operation is inside the marked fixed chart. This is injectivity, not a claim about correction of a prescribed number of wrong table entries or the existence of a Moore graph.
