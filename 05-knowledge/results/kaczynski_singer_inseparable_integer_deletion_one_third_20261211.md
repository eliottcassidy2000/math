# The exceptional binary Singer insertion deletes one third after unwrapping

2026-12-11. [Gauss's inseparable cyclic insertion](gauss_singer_cyclic_inseparable_unique_worst_insertion_20261211.md) and [Shannon's doubling identification](shannon_singer_inseparable_patch_exact_cycle_and_deletion_spectrum_20261211.md) have a deterministic integer-lift limit. Uniformly over all translations that move the chart and its exceptional insertion point together and then unwrap into 0,...,M-1,

    minimum deletion count = k/3 + O(k^(3/4) log² k),

where k=q+1 and M=q²+q+1. This applies to the single exceptional insertion in the binary Singer family, not a typical-point law for all insertions.

## The wrap test is an exact Bernoulli coding of doubling

Translate the exceptional insertion to 0 on the cyclic group. The resulting chart D is invariant under doubling b->2b. To unwrap after moving the insertion to the representative x, use old points a=(x+b) mod M. The cyclic collision 2a=x+c survives as an ordinary equality precisely when x<=2a<x+M. Normalize A=x/M and t=b/M. This is exactly

    t in J_A=[0,(1-A)/2) union [1-A/2,1).

On the real circle, doubling T(t)=2t mod 1 maps J_A bijectively onto the whole circle, piecewise by slopes 2: the two pieces have images [0,1-A) and [1-A,1). The complement is the other bijective branch, since J_A is a half-circle interval. Consequently under Haar measure the process 1_(J_A)(T^j t) is i.i.d. fair binary, **for every A**. For any prescribed word of length L, inductively pulling back through these full branches gives measure 2^(-L).

The preimage of each symbol boundary under T^j has at most a constant times 2^j points. Thus any length-L word condition is a union of O(2^L) intervals. A Singer chart has |Fourier|=sqrt(k-1) at every nontrivial character; the interval L1 bound gives discrepancy O(sqrt(k) log M) per interval, uniformly. Therefore its empirical count of each length-L wrap word is

    k·2^(-L) + O(2^L sqrt(k) log M),                         (1)

uniformly in x. This uses arithmetic Fourier discrepancy to convert the exact Haar coding into a deterministic chart statement.

## Matching costs on runs

The doubled collisions correspond to edges of the doubling permutation, retained according to the wrap test. Every maximal run of ell retained edges in a cycle that has a gap gives a path whose minimum vertex cover is ceil(ell/2). A cycle with every edge retained costs at most its edge count. A two-cycle presents two directed copies of one edge, still consistent with the same ceiling. The separate possible equality a+b=2x increases the deletion optimum by at most one, by deleting one endpoint if necessary.

Every finite run of length ell appears once as the marked pattern 0 1^ell 0. Hence, using (1) up to L, its contribution has Haar average

    sum_(ell>=1) ceil(ell/2) 2^(-ell-2) = 1/3.

The weighted discrepancy for short runs is O(L 2^L sqrt(k) log M). Long runs and completely retained cycles contribute at most L times the number of occurrences of an all-1 word of length L: a run of m>=L contains m-L+1 windows, and m<=L(m-L+1). Fully retained cycles also satisfy the bound, even if their length is below L, by following their periodic readout. Use (1) again. With L=floor(log_2 k/4), these errors and the Haar tail are O(k^(3/4) log² k). This proves the asserted lift law. In particular the cyclic exceptional cost near one half and the integer cost near one third are genuinely different observables.

Finite illustration: for q=64 using the trace-zero Singer chart last rewrapped at x near 0, M/4, M/2, M-1, the doubled-edge cover sizes are 23,26,18,24. These finite numbers do not enter the proof.
