# Prime-power tree seams: nested cut supports and an exact star law

This is the pinned-leg counterpart of the [universal-filler prime-power correction](https://github.com/eliottcassidy2000/math/blob/main/research/cauchy-wired-smith-exact-cover-load-law.md). It extends the [two-arrival tree metric](./weil-wired-polarization-minimal-margins-tree-distance.md), not the universal exact-cover gadget.

Let P=p^a, p prime, a≥1, and let a tree have one name of capacity P at each vertex and one leg of margin P on each edge, allowed only at its two endpoints. In addition there are exactly P unit legs in total. Some units have marked vertices, with multiplicities m_v, and all other units can go anywhere in the tree. All unit legs have multiplier one. Write x_v for the final unit count at v.

## Exact layers

For an edge cut A|A^c the edge leg sends P−x(A) to the A side, where x(A)=sum_{v∈A}x_v. These formulas apply simultaneously by adding the branch masses at each vertex. For 0<s<P the identity binom(P,s)=(P/s)binom(P−1,s−1) gives

    v_p binom(P,s)=a−v_p(s),

because all base-p digits of P−1 are p−1 and binom(P−1,s−1) is nonzero modulo p (compare coefficients of (1+X)^(P−1) over F_p). The endpoints s=0,P cost zero. Hence the exact loss is

    sum_{j=1}^a |{edges e : x(A_e) != 0 mod p^j}|.

These supports are nested; the last is the minimal subtree joining vertices with x_v>0. It is a Steiner subtree inside a fixed tree, not a choice of graph edges in a general Steiner optimization. The individual cut tests depend on which units enter which component, echoing the [marked cut versus scalar distinction](https://github.com/eliottcassidy2000/abstract-structures/blob/main/atlas/weil-foundations.md). The [fixed articulation charge](https://github.com/eliottcassidy2000/abstract-structures/blob/5ef261785c4d1b94020c18d15cc3cd5dce0e999a/research/moonshine-wired-polarization-block-cut-exact-seam.md) instead holds once block margins have already been fixed.

## Exactly when only the top layer pays

Let S be the subtree joining the marked vertices (with a nonempty mark set). Every edge of S pays at least once. The lower bound |E(S)| is attainable iff

    sum_v ceil(m_v/(P/p)) ≤ p.

If there is equality with |E(S)|, no positive mass can lie outside S; all cuts inside S have masses divisible by P/p, since lower-layer charges vanish. Root S and subtract the children's cut masses from a parent's cut mass to see that every x_v is a multiple of P/p. This gives necessity (if S is a singleton, all mass goes there). Conversely round each mark count up to a multiple of P/p, and put the leftover, also a multiple of P/p, on any marked vertex. This charges exactly the edges of S, once each. For one mark at each of t distinct vertices the threshold is t≤p, not t≤P.

## Exact loss on a star

Take one mark on each of t distinct leaves and none elsewhere, 2≤t≤P; there may be other unmarked leaves. Put Q=p^b, where b is the largest integer with t p^b≤P, and let j=floor((P−tQ)/((p−1)Q)). Then the minimum loss is exactly

    t(a−b)−j.

Every marked leaf has count in [1,P−1] because there is another marked leaf. Unmarked leaves can be emptied into the center, which cannot increase the loss. Replace each marked count by the power p^v with v its p-adic valuation and move the excess to the center; this leaves the marked loss unchanged. We must now maximize the sum of t exponents under the mass budget. For a fixed exponent sum a minimal-mass allocation has exponents differing by at most one: replacing i,k by i+1,k−1 when k≥i+2 strictly decreases p^i+p^k. Thus the best total uses j leaves with pQ and t−j with Q, with unused mass at the center. E.g. P=8, p=2 and t=3 gives sizes 4,2,2 and loss 5 although the plain subtree has only three edges. Unlike the two-arrival case, the positions alone no longer determine the cost.

Checked 1408 star parameter pairs with p in {2,3,5,7}, P≤343 and 2≤t≤P by dynamic programming over the used mass: at each marked leaf append each possible p-power, record maximum exponent sum at every mass, then take the maximum over masses ≤P.

The same data distinction occurs in comparing [tetrahedral Gram forms on a named plane](https://github.com/eliottcassidy2000/math/blob/main/05-knowledge/results/lagrange_ternary_tetrahedra_exact_label_gram_gluing_20261211.md) and in the [actual-prime parity shadow](https://github.com/eliottcassidy2000/math/blob/main/research/weil-gilbreath-actual-parity-random-mark-series-unconditional.md): one layer can be exact and still omit the higher-precision choices. Neither example turns the finite tree formula into an actual-prime estimate.
