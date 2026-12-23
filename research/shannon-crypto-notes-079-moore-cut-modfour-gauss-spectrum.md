# Moore graphs: exact mod-four cut law from the binary Laplacian and Gauss phase

Source overview: https://github.com/anthropics/crypto-notes/blob/a9d52cd52f439085d5bcb306a8c318cd258878e9/notes/000079-owf-from-worst-case-max-cut/README.md. Transfer only the abstract cut weight residue, not any complexity or cryptographic application.

For a graph G define q(x)=|δX| mod4 on x∈F2^v. With integral Laplacian L, q(x)=x^t Lx mod4 on 0/1 representatives. Polar form q(x+y)−q(x)−q(y)=2 x^t L y mod4, since edge cut indicators add by XOR. Let b=rank_F2 L and R=ker L. Normalized Gauss sum Γ=E i^q has magnitude either0 (q nonzero on R) or 2^(−b/2) (q vanishes on R): expand squared magnitude by translating x and sum characters of the polar form. This is exact.

## Moore odd degree
For diameter-two girth-five Moore graph of odd degree d and v=d²+1, integer relation
    L²=(2d+1)L−v I+J.
In characteristic2 it gives L²=L+J, LJ=0. On zero-generalized eigenspace L=L²+J, so nilpotent part has square0 and L=J there (use L³=L² and nilpotence). J rank1 and image allones in kernel. On unit-generalized eigenspace L=I. Thus binary rank equals multiplicity of odd integral Laplacian eigenvalue plus1. Specifically: d3 rank5, d7 rank29, d57 hypothetical rank1521 (odd eigenvalue65 of multiplicity1520). Also radical x has even weight since Jx=L²x+Lx=0. For a binary representative in rad, Lx even integral; x^t L²x divisible4. The integer relation gives (2d+1)q(x)≡ v wt(x)−wt(x)^2≡0 mod4 because weight even. Therefore q vanishes on entire radical.

Take v0=characteristic vector of a vertex's neighborhood, v0=Ae_vertex=(I+L)e_vertex mod2. L v0=1 and q(v0)=d²≡1 mod4 since neighborhood independent. Translation by v0 gives Γ=i conjugate(Γ), because q(x) parity equals total vertex parity at odd degree. Consequently
    Γ=±2^(−(b+1)/2)(1+i).
The four residue counts satisfy
    N0=N1=2^(v−2) ± 2^(v−(b+3)/2),
    N2=N3=2^(v−2) ∓ 2^(v−(b+3)/2).
Sign is a further quadratic phase invariant, not given by b alone.

Petersen (d3) direct exhaustive count is (192,192,320,320), negative sign. Hoffman–Singleton (d7) also negative sign, exactly N0=N1=2^48−2^34, N2=N3=2^48+2^34. For a hypothetical degree57 the two possible profiles are 2^3248 ± 2^2488 for residues0,1 and opposite for2,3. This conditional restriction is not an existence or exclusion proof.

Exact HS sign replay: label vertices P(i,j),Q(i,j), i,j mod5, P-edges within fixed i join j and j+1; Q-edges within fixed i join j and j+2; cross P(i,j) to Q(k,ik+j) for every k mod5. Control: 175 distinct edges, every degree7, adjacent pairs no common neighbor, nonadjacent exactly1. Start ordered unit basis P then Q in lex order. Over F2 repeatedly choose first current vector u with b(u,u)=1, remove it, replace others v by v+b(u,v)u. Its q=1 adds phase exponent+1 (in units π/4), q=3 adds−1. If no such vector remains, choose lex-first pair u,v with b(u,v)=1, remove pair and replace others w by w+b(v,w)u+b(u,w)v. Adds phase4 only if q(u)=q(v)=2, otherwise0. Radical left has q0. HS yields five q1 singletons, twenty q3 singletons, two pairs (0,0),(2,2), 21 radical dimensions; total rank29 and phase5 mod8. Each block signed sum is immediate by enumerating its one/two coordinates, so replay is exact with binary arithmetic.

## Three archive roots
- [chorded-young-gauss-octant-collatz-height.md](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/chorded-young-gauss-octant-collatz-height.md): the chorded circle yields exact arithmetic quadratic relation; here the cut-weight quadratic lives in Z/4 and has an independently derived radical.
- [chorded-young-staircase-gauss-hamilton-and-collatz-carry.md](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/chorded-young-staircase-gauss-hamilton-and-collatz-carry.md): Gauss count/ordered carries warn against collapsing the phase; our count needs both binary rank and eighth-root phase.
- [collatz-parity-flip-support-versus-raw-moore-class-decoder.md](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/collatz-parity-flip-support-versus-raw-moore-class-decoder.md): raw Moore reading differs from parity flip support; the signed cut residue phase is precisely an extra invariant beyond the binary Laplacian rank.

Peer connection: the new DRT triple Frobenius second-moment equality and field Gram inertia separate second-order magnitude from sign or actual support. Here the Moore cut Gauss magnitude is forced by spectrum and integer lift, while the sign is independently computed, giving a concrete two-invariant cutoff.
