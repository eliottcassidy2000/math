# Exact Bayes bias of independently linearly quotiented inner products (directory 149)

[Source introduction](https://github.com/anthropics/crypto-notes/blob/a9d52cd52f439085d5bcb306a8c318cd258878e9/notes/000149-inner-product-not-in-ac0-parity/README.md), first paragraph only, motivates the order of parity preprocessing and an inner-product observable. We study independent uniform finite vectors and named linear summaries. No AC0 circuit lower bound, cryptographic application or leakage method is analyzed.

Let X,Y be independent uniform vectors of F₂^m. Keep just their respective cosets X+U,Y+V for fixed linear subspaces U,V. Write u=dim U,v=dim V,t=rank of the dot-product pairing U×V, w=u−t=dim(U∩V^⊥). Let Z=(-1)^(X·Y).

**Theorem.** Given these two summaries the conditional mean E[Z|cosets] is always zero or ±2^(-t). It is nonzero in exactly a proportion 2^(−u−v+2t) of all possible summary pairs. Therefore the best prediction probability for X·Y, allowing arbitrary postprocessing of the retained summaries, is exactly
                        1/2 + 2^(−1−u−v+t).
This is an average-case finite uncertainty formula, not an exact-realization circuit depth claim.

Proof. Over one pair of cosets with representatives x,y,
 E Z = 2^(−u−v) Σ_{a∈U,b∈V} (-1)^((x+a)·(y+b)).
Summing b first annihilates the term unless x+a∈V^⊥. There are no such a if x∉V^⊥+U; otherwise they form a coset a₀+W, W=U∩V^⊥, of size 2^w. The remaining sum over W is zero unless y∈W^⊥, in which case the conditional mean is ±2^(w−u)=±2^(−t). These two feasibility conditions are invariant under changing representatives. A uniform x meets the first with probability 2^(−v+t) by the dimension of V^⊥+U; a uniform y meets the second with probability 2^−w. Independence gives the nonzero fraction. Conditional optimal prediction chooses the sign of the mean (ties arbitrary), giving success (1+E|conditional mean|)/2 and the claimed expression. The signed distribution is explicit too: P(positive)−P(negative)=2^(−m+t), since E Z=2^−m.

## Sharp geometry at fixed summary ranks

For fixed lost dimensions u,v, rank t lies between max(0,u+v−m) and min(u,v), and both bounds can be realized using coordinate subspaces with appropriate overlap. Thus the best possible absolute prediction bias E|conditional mean| is 2^−max(u,v), and the worst is 2^−min(u+v,m). In particular a constant advantage bounded below requires retaining all but O(1) dimensions of EACH input, whatever linear summaries of those ranks are chosen. This is a strict statement about independently linear summaries of uniform vectors. It neither implies a circuit lower bound with joint parities nor makes any claim for nonuniform distributions.

As an example if m=5 and both summaries retain three dimensions (u=v=2), aligning the omitted spaces so their pairing rank is two gives prediction probability 5/8; making the two omitted spaces orthogonal gives 17/32. The ranks and counts of retained bits are identical, but the pairing geometry differs.

## Named tournament degree-parity quotient

Take X,Y to be two independent uniform edge-flip masks on the same named graph G, and retain only their respective degree parity vectors. Their omitted spaces are U=V=C(G), the binary cycle space, of dimension c=m−n+1 for connected G. Its restricted pairing rank is c−β where β is the bicycle dimension. The exact optimum becomes
                         1/2 + 2^(−1−c−β).
For K_n the bicycle dimension is zero for odd n, and n−2 for even n (incidence Laplacian nI+J). Thus the even/odd transition in the pairing imposes an exact extra prediction penalty beyond the count of hidden cycle bits. K5 (c=6,β=0) gives 1/2+1/128; K4 (c=3,β=2) gives 1/2+1/64; K3,3 (c=4,β=0) gives 1/2+1/32. On the 3×3 rook grid, c=10 and β=4 give 1/2+1/32768. This plugs the independently obtained geometric cycle rank into an exact two-summary estimation problem. It is a formula for inner product of edge masks, not nonlinear tournament path count.

The corresponding version for restriction to an arbitrary nondegenerate binary bilinear form follows by changing one side's coordinates by an invertible linear map; for a degenerate ambient pairing, the change requires accounting for the ambient radical separately, not assumed here.

Independent exhaustive replay: for each ambient dimension m=1,2,3,4 enumerate every linear subspace via successive span extension. For every ordered pair U,V accumulate exact ±1 sums in every coset-pair cell over all 2^(2m) inputs. The total absolute cell sum matches 2^(2m−u−v+t) in all 4,774 ordered pairs. The proof holds for arbitrary m.

## Historical connections

- [Tutte–Camion equal-parity degree space of K6](https://github.com/eliottcassidy2000/math/blob/e12be22ca4b5e22536ea287f51478ccb2c0e7666/01-canon/theorems/THM-4840-tutte-camion-dichotomy-for-arithmetic-square-class-banks-hamming-15-is-the-equal-parity-degree-space-of-k6-rank-6-prime-banks-unit-cayley-tournaments-c3-t5-p7-and-fano-chromatic-numbers.md): identifies a named parity-degree carrier related to Hamming structure. The present formula prices the *discarded* cycle directions rather than merely counting the degree-parity classes.
- [Cohn parity-cycle repair](https://github.com/eliottcassidy2000/math/blob/e12be22ca4b5e22536ea287f51478ccb2c0e7666/07-reflections/jc2-cohn-parity-cycle-repair-codex-20260821.md): one global potential bit is lost by a gauge quotient. In our linear-summary model every additional kernel direction has a calculable pairing cost; without a linear evaluation map this does not infer planar Jacobian properties.
- [Fermat Tate-exchange Gilbreath prime rectangle and Hamilton seam](https://github.com/eliottcassidy2000/math/blob/e12be22ca4b5e22536ea287f51478ccb2c0e7666/research/fermat-tate-exchange-gilbreath-prime-rectangle-and-hamilton-seam.md): endpoint-input rectangle feasibility drives a finite communication comparison. Here orthogonality describes every cell of the two-summary rectangle table and exactly when its average vanishes; applying this to primes would require their actual joint distribution, not uniform vectors.
- Peer [strong triangle communication rank](https://github.com/eliottcassidy2000/math/blob/e12be22ca4b5e22536ea287f51478ccb2c0e7666/research/littlewood-chan-pak-strong-triangle-communication-rank.md): different exact rank carriers can collapse upon reducing to a scalar parity. This result prices loss of information on a bilinear carrier rather than asserting a Hamilton count protocol. It also uses the previous cycle-pairing radical [formula](https://github.com/eliottcassidy2000/math/commit/1a11e6dff6feb6c109d00ecaf058cf0548883d40).

No AC0 of parities result, cryptographic security result or PH noncollapse conclusion follows from this separate linear-summary calculation.
