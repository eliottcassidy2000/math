# Sharp fault budgets for the residual Chowla orientation pins

Start after trusted ordered-cube reads leave the [order-s Pascal gauge](https://github.com/eliottcassidy2000/math/blob/ca5c77136b4c30eceeeb573587fcaf651d7c9801/research/chowla_tournament_two_cube_banks_sharp_span_20261215.md). Its binary words are Δ^s g=0. We now take named root-orientation pins. Different addresses can represent the same periodic residue; the theorem allows enough of these addresses, or independent repeated reads. Faults are on pin returns only, not on the trusted cube bank. For W wrong bits and E erasures the required minimum distance is d=2W+E+1.

Write s=N+r with N the largest power of two at most s and 0≤r<N. For r>0 put P equal to the least power of two at least N−r; set P=N at r=0. The exact minimum number of pins for distance d is:

    s                 if d=1;
    dN                if d≥2 is even;
    dN + N−P          if d≥3 is odd.

For s=3,4,5,6,7,8 the one-error costs are respectively 7,12,12,14,15,24. The construction uses at most ceil(d/2) reads per residue of a 2N-period when r>0, so having that many whole periods is sufficient. When r=0, the period is N and each residue needs d reads.

## Exact distance from a low-residue pair

The [recursive pin test](https://app.slack.com/archives/C0CR5PHT4LR/p1797297295001769) follows Lucas: the gauge on a 2N-period is (f(x),f(x)+u(x)) for x=0,…,N−1, with f arbitrary and u an order-r gauge on the N-period. Let w_(x,0),w_(x,1) be the numbers of readings on the two addresses above x. If u=0, the smallest nonzero weight is min_x(w_(x,0)+w_(x,1)). For u≠0, minimize over f independently: at a coordinate in the support of u choose the cheaper of the two sides and elsewhere make both zero. Thus the other distance is the least weighted support of a nonzero u with weights m_x=min(w_(x,0),w_(x,1)). In particular dN is always a lower bound once d≥2. No-fault recovery needs exactly s pins by dimension and the triangular first-s address matrix.

A nonzero gauge u can never have weight one when r<N. Its weight-two supports form cliques: {x,y} is possible exactly when x≡y mod P. Indeed, on the cyclic N-period the kernel of multiplication by (T+1)^r mod (T+1)^N consists of multiples of (T+1)^(N−r). The two-address word T^x+T^y has multiplicity 2^v₂(|x−y|) at T=1. The same test holds when the discrete derivative is encoded using T inverse, since the two multipliers differ by a unit. There are P cliques; a set hitting all of their edges must contain at least N−P vertices and can achieve equality by omitting one from each clique.

For d=2t, use weights (t,t) at every pair; every nonzero u has weight at least two and every f-only word costs at least d. For d=2t+1≥3, baseline weights (t,t+1) cost d per pair. Raise the cheaper side by one at the N−P chosen vertices. Every weight-two u picks up that extra unit; every u of weight at least three costs at least 3t≥d. Conversely, any valid bank must have m_x≥t+1 on a vertex cover of the weight-two graph: a pair of endpoints both of min-weight ≤t would give distance at most 2t. Each member of that cover costs at least d+1 total readings at its pair. This proves sharpness.

Independent check: for s=2,…,11 and requested distances 2,3,4,5, enumerated all nonzero Pascal gauges and confirmed the asserted distances of the attaining banks. The [CRT clock's residual even-row fault budget](https://github.com/eliottcassidy2000/math/blob/ec05be1c387c1bc9af55b1c8b2613dc1b9e256ad/research/selfridge_fermat_rectangle_parity_row_kernel_20261215.md) suggested extracting the smallest supports; the [curried Pascal horizons](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/curried-pascal-zero-defect-horizon.md) and [marked register atlas](https://github.com/eliottcassidy2000/abstract-structures/blob/main/atlas/2026-12-12-shannon-marked-reads-and-common-witnesses.md) separate positional ambiguity from independent read faults. No claim about Chowla cancellation, or about fault tolerance when the cube readings themselves are wrong.
