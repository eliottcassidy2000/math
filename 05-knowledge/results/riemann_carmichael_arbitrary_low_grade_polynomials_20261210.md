# Any low-grade count polynomial occurs on an odd-totient prime roster

**Status: PROVED** for roster-restricted fibres. The unrestricted fibre may have extra supports or a smaller minimum; this is not a construction of singleton totients.

The [cycle family](riemann_carmichael_unbounded_grade_one_exchange_20261210.md) decouples the immediate cost gap from the support distance. A complete multipartite graph decouples **every coefficient in a prescribed finite window** from that distance.

**Theorem.** Given K>=1, nonnegative integers c_1,...,c_K and R>=1, there are an odd part D and an allowed roster of odd primes such that the admissible supports on that roster have a unique minimum S_0 and relative-cost polynomial
`1 + c_1 z + ... + c_K z^K mod z^(K+1).`
Every support distinct from S_0 in these grades differs from it on at least R optional prime labels. The nonedge guards can be forced by the valuation rows, not separately pinned in.

## Construction

Use the [edge-guard ledger](riemann_carmichael_unpinned_graph_guards_20261210.md) with an equal-size complete multipartite graph. Take one reference part of size m with 2m>=R, plus c_g other parts of the same size for each 1<=g<=K; add one dummy part of grade K+1. Write d for the common vertex degree. Give every edge guard a common cost H>=K+2. Every optional vertex has cost one except one marked vertex per nonreference part, whose cost is 1+g for its designated grade, or K+2 for the dummy. All these exact costs can be imposed by the residues 1+2^c modulo 2^(c+1), independently of the odd-row CRT conditions, using [Dirichlet's theorem](https://arxiv.org/abs/0808.1408). As in the cycle family, raise each nonedge capacity by one above its whole-roster debit, so its scoped absorber is forced.

In the exact graph ledger, an optional set I must be independent, hence is contained in one part. For that I the cheapest support drops every hit edge guard, gaining profit
`(H d-1)|I| - g * 1_(marked vertex of its part is selected)`
relative to the empty optional support; use g=0 in the reference part. The profitable full reference part is the unique best optional set. A different full part of grade g loses exactly g units. Any proper subset of any part loses at least H d-1 >= K+1, regardless of its marked vertex, and any reinsertion of a hit guard costs H>K. These facts prove the prescribed count, with no hidden multiplicity from edge guards. Distinct full parts are disjoint, so switching changes exactly 2m optional labels, possibly with further changes among edge guards.

## Consequences and scope

Within a fixed roster, log-concavity, unimodality and the absence of internal zero grades cannot follow from the ledger alone, even arbitrarily close to a unique minimum. For instance the coefficients (1,0,3,0,1) through grade four are realized by the reference part, three grade-two parts, one grade-four part and the dummy.

Nor is there a general radius bound for recovering the first K layers: m can grow after the entire prescribed coefficient sequence is fixed. The multipartite construction cannot justify a claim about the unrestricted fibre, because primes outside the roster are not controlled. A rigidity property useful to Carmichael must use something beyond the generic conditioned ledger, such as the location of new primes outside the roster or truly unrestricted optimality.
