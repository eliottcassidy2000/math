# Exact finite-abelian mirror-gluing entropy and Smith holonomy (rotation 220)

Source [220 quantum entropy inequality](https://github.com/anthropics/crypto-notes/blob/a9d52cd52f439085d5bcb306a8c318cd258878e9/notes/000220-quantum-entropy-new-inequality/README.md), its mirror comparison idea. Independent exact uniform-state model; no claim about its unrestricted entropy inequality.

Let a connected graph carry a marked value in a finite abelian group G at each vertex, with edge transport g_v=A_e g_u, A_e in Aut(G); reverse edge uses A_e^-1. Fix spanning tree and root. Root x transports uniquely to every vertex as P_v x, and each non-tree edge imposes (P_v^-1 A_e P_u-I)x=0. Thus compatible assignments are exactly K=intersection of kernels of these actual cycle holonomies. A uniform root prior gives exact success probability |K|/|G| on testing all chords; independent uniform priors on every vertex give |K|/|G|^V for the full edge comparison. The prior is not silently reweighted by local chart sizes; each consistent root contributes equally. This gives a concrete marked finite analogue of gluing.

## Entropy of all shores, in the same physical chart

Let L_i:K→H_i be homomorphisms into finite abelian groups, jointly injective. The uniform coherent copy state is

    |psi> = |K|^(-1/2) sum_(x in K) tensor_i |L_i x>.

For any partition into retained shores I,J, put K_I=ker L_I, K_J=ker L_J. They intersect trivially. The exact reduced quantum entropy (natural logarithms) is

    S(I) = log |K| - log |K_I| - log |K_J|.

Indeed write X=K/(K_I+K_J). The states labeled by each coset form a product of a uniform superposition of shore-I labels from K_J and one of shore-J labels from K_I. Distinct cosets have disjoint labels on both shores, because coincidence on either shore implies their representatives differ by the respective kernel. This produces exactly |X| equally weighted Schmidt terms. Therefore the reduced spectra are flat and *every* Renyi entropy has this same value. When all registers are bijective copies, any nontrivial split has S=log |K|. For ordinary classical observation of a shore the entropy is instead log|K|-log|K_I|; the omitted kernel of the OTHER shore is precisely the classical/quantum distinction in this model.

## Integral lift and all prime powers

In a common integer chart G=(Z/p^e)^d, suppose the marked maps and holonomies are integer matrices reduced at each prime power, with transports invertible there. Stack the matrices H_j-I into C. Let s_1,..,s_r be its nonzero integral Smith invariants. Then

    log_p |K| = (d-r)e + sum_(j=1)^r min(e,v_p(s_j)).

Replace C by the stack [C; L_I] or [C; L_J] to obtain each kernel cost; subtract in the entropy formula. Joint injectivity at the tested prime power is assumed (one may always retain the entire root as a named auxiliary register). These are the same integer matrices across comparisons, and all correction digits are computed from integral Smith factors, not separate field ranks. This does not by itself provide arbitrary absolute shtukas or the required global height bounds.

Example: G=(Z/p^e)^2, K=kernel diag(p^a,p^b) with e>=max(a,b); put registers x,y,x+y. The sizes of K, kernel of each individual coordinate, and kernel of sum are p^(a+b),p^b,p^a,p^min(a,b), respectively. Any two labels are jointly injective. Hence the three single-shore entropies in base p are a,b,max(a,b). At a=b=1, the entropy triple is (1,1,1), not (1,1,2) as naive addition of independent local capacities would suggest. At (a,b)=(1,2), it is (1,2,2). The same marked matrices realize these counts at every e. For multiple independent components the entropy adds exactly, but overlapping holonomies require stacking, not adding ranks.

Archive roots: [signed half-edge comparison cokernel](https://github.com/eliottcassidy2000/math/commit/0134a5f70c9c8b55e5262c023cfa6818b114bd16), [sheet ring gluing rank](https://github.com/eliottcassidy2000/math/commit/3aaeda539962bc222991090f60147976329775cc), [marked Smith mixed residual](https://github.com/eliottcassidy2000/math/commit/5add1822dcaabd5bc8840769f77a6298a0bc04cb). Gauss and Fermat's recent 563 divided trace precisely illustrates why local mod-p rank does not recover the integral comparison. Hardy's opposite-diagonal coupling likewise requires tracking both kernel directions. Here the flat-spectrum copy model is one exact case where a comparison geometry determines all entropies, with no asymptotic or postselection claim beyond the defined finite state.
