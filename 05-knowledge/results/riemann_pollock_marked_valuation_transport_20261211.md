# Five-cube local collisions as marked valuation transport

**PROVED** (finite-level transport identity); **INHERITED** (the conditional
bad-prime collision factors used in the applications). No integer
representation assertion.

Let m,n be the two centres in the five-cube chart
F(m,w,x,y)=4m³+w³+6m(x²+y²). Fix a finite partition of the centre space
into marks, and conditionally sample the two centres **independently**
within their respective marks. The two triples of other witness inputs
remain independent Haar. Assume the two mark marginals coincide, with
weights w_i; couple the marks by any matrix π with both marginals w.
This setup includes independent centres and also nontrivial dependence
confined to the marks. It excludes couplings such as n=m, which still
couple angular data inside a mark.

At depth h let μ_i(z) be the conditional law of the resulting witness
value mod p^h. Make each conditional probability vector Euclidean by
setting v_i(z)=p^(h/2) μ_i(z). Then the collision factor at depth h is

    L_h(π) = Σ π_ij <v_i,v_j>
           = Σ w_i ||v_i||² − ½ Σ π_ij ||v_i − v_j||².

The first equality is conditional independence, and the second is
polarization plus the two marginal identities. The formula is also a
primitive-frequency identity by finite Fourier transform. In particular,
diagonally coupling the marks maximizes the collision factor at every
depth, with equality precisely if mismatched marks have the same
conditional witness law at that depth. Whenever all conditional collision
limits are finite, passage to the limit preserves the identity. The
natural graph is a **weighted symmetric comparison graph** on distinct
conditional laws, not a tournament. Discarding the mark or its angular
conditional law can erase all the weights. Compare the
[tournament dictionary's cut obstruction](riemann_tournament_circuit_blind_cut_and_path_complete_20261211.md):
here the common mode cancels exactly, but for Euclidean rather than
mod-two reasons.

For the binary marks unit/nonunit, put δ=Pr(both nonunit), with Haar
marginals. Write U, M, N for the unit/unit, mixed, and nonunit/nonunit
collision factors. Then

    L(δ) = (1−2/p)U + (2/p)M + δ (U−2M+N).

The slope is nonnegative by the transport identity; it is the limiting
squared distance between the two conditional distributions, not the
difference between the two diagonal collision factors.

Using the [all-centre bad-prime calculation](kaczynski_pollock_independent_centre_all_prime_20261211.md),
where the three factors are already computed independently within
each stratum, this gives the exact laws

    p=2: L(δ)=1+(24/31)δ,      0≤δ≤1/2;
    p=3: L(δ)=23/18+(373/242)δ,  0≤δ≤1/3.

The independent values come at δ=1/p², namely 37/31 and 526/363.
Perfectly coupled marks, while still independently sampling the centres
inside them, give respectively 43/31 and 645/363 (=215/121).
In particular, at 3 the same nonunit indicator can increase the factor
even without any equality of centre values. Conversely the constant
term at δ=0 is already >1, so eliminating joint nonunits is not the
same as eliminating all local collision excess at this bad prime.

A useful next test is a depth-two valuation-and-angular partition at 3.
The transport identity remains valid with conditionally independent
sampling, and the new cost matrix can quantify which pieces of angular
dependence were suppressed by the binary partition. A claim for an
actual fixed additive gap or ratio still needs a calculation with
conditional dependence **inside** the strata.
