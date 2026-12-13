# Error distance of all four-point seam trits

For q=2^n, n>=4, consider the code of all physically realizable binary covector seam masks measured by the sum of six edges on each four-point affine plane, modulo 3. Its minimum trit Hamming distance satisfies

    ceil(q(q-2)/3360) <= delta_3(q) <= q(q-4)/16.

In particular its correctable adversarial error budget is of order q^2, although the complete code uses order q^3 trits.

## The binary edge distance is exactly q/2

The XOR of two seam masks is the graph D(x,y)=(f(x)+f(y))(x+y) for the difference covectors. Suppose D has M positive edges, with 0<M<q/2. Choose one endpoint of each edge to obtain an independent complement A with |A|>q/2. It affinely spans the whole board. Translate an origin in A to 0 and subtract the common f(0).

The equations D=0 among an affine basis in A now say that its covectors are restrictions of an alternating linear map. Subtract it, so the basis and origin have zero covectors. For every other x in A, D(x,0)=0 gives f(x)(x)=0, and D(x,e_i)=0 then gives f(x)(e_i)=0. Thus all A covectors vanish in this gauge.

Let k denote the number of remaining nonzero covectors, 1<=k<=M. A nonzero row evaluates to 1 on exactly q/2 edge directions. At most k-1 of these directions meet another nonzero row; all other ones are genuine differing edges, counted only once. Therefore

    M >= k(q/2-k+1) >= q/2,

a contradiction. Conversely one nonzero row changes exactly q/2 edges.

## Transfer to trit distance without assuming sparse changes

A marked edge lies in [n-1 choose 3]_2 affine four-flats, and a four-point plane lies in [n-2 choose 2]_2 of them. On any four-flat containing at least one differing edge, the [sharp sixteen-row decoder](additive_seam_four_point_mod3_unrestricted_binary_inverse_20261213.md) guarantees some differing plane trit. Since each four-flat contains at most 120 differing edges, double counting yields

    delta >= (M/120) [n-1 choose 3]_2 / [n-2 choose 2]_2
           = M(q/2-1)/840.

The binary distance supplies the stated uniform lower bound.

## Exact profile for a one-row change

Edit only x by a nonzero covector lambda. Each affected plane contains x and is uniquely indexed by an unordered pair of edge directions d,e with lambda(d)=lambda(e)=1. Exactly these two incident edges flip. The trit changes if and only if their original bits agree (opposite bits cancel as integers). Write a for the number of original bad edges among these q/2 directions. Then the distance is exactly

    binom(a,2)+binom(q/2-a,2).

All a are possible: for any desired bit on each edge out of x choose independently the covector at its other end. The balanced choice gives q(q-4)/16; the monochromatic choice gives q(q-2)/8. All planes not described are unchanged.

## Concrete global correction

Decode each four-flat separately; set an arbitrary output if no valid local board exists. Vote edge by edge across four-flats. If E trits were corrupted, at most E [n-2 choose 2]_2 charts see an error. For each wrongly voted edge, at least half its charts must see an error. Since an erroneous chart can contribute to at most 120 mistaken votes, at most 1680 E/(q/2-1) edge estimates are wrong.

For E < q(q-2)/13440, fewer than q/4 edge estimates are wrong. More than q/2 vertices have no erroneous incident edges. Sampling an affine basis uniformly by sampling each point outside the previous affine span gives an all-clean basis with inverse-polynomial probability: if the clean set is only narrowly larger than q/2, the final choice still has probability at least 2/q, and each earlier choice has probability at least 1/3. Complete the candidate from its anchor edges using the [sparse tomography equations](additive_seam_unrestricted_sparse_trit_tomography_20261213.md). Accept only if the candidate contradicts at most E observed trits, so uniqueness follows from the lower distance bound. This is an expected-polynomial-time decoder, not just a packing bound.
