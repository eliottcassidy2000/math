# Erdős #25: an exact min-cut test for mixed CRT orientations

**PROVED, restricted deterministic criterion; FINITE-EXACT optimizer.** A congruence pairing \(d\mid n,\ e\mid n+1\) can pay for its harmonic mass using either factor as its tag. The least cost of orienting a finite collection is a directed minimum cut, with full joint divisibility atoms, not an additive price per edge. Uniform boundedness of these finite cut costs along an exhaustion suffices for logarithmic density of the infinite mixed family.

## 1. Orient the actual rules

Let the edge set consist of pairs \((d,e)\) with \((d,e)=1\), using the actual activation modulus \(de\); assume these products are distinct as in [#25](https://conjectures.io/problems/erdos25-erdos-25). Regard the \(d\)- and \(e\)-indices as two separate copies even when their integer labels coincide. Assign each edge either to its \(e\)-group (tag on \(n\)) or to its \(d\)-group (tag on \(n+1\)). With \(\beta(S)\) the profinite mass of the union of multiples of \(S\), define

    cost = Σ_e β({d : (d,e) pays at e})/H_e
         + Σ_d β({e : (d,e) pays at d})/H_d.

[Harmonic tag packing](erdos25_multiplicative_tag_packing_erdos_20261210.md) gives uniform bounds by absolute constants times these costs, group by group. For the second orientation use \(t=n+1\), whose tag is \(1\bmod d\). For fixed groups finite rule prefixes suffice by the finite-unit affine chart, regardless of other groups. Thus a finite total cost proves density equal to the original profinite Haar union. All comparisons use the original product \(de\) for activation; orientation is only an accounting decision.

## 2. Finite directed cut, with exact atom compression

For each \(e\), form the finite probability atoms of the divisibility indicators \((1_{d\mid W})_{(d,e)}\) on one profinite integer \(W\). An atom can be represented by a residue modulo the LCM of its incident \(d\)'s, but it is enough to keep each distinct incidence pattern once with its exact combined mass. Alternatively build the atoms as products of the finitely many valuation intervals cut out by the incident prime-power thresholds, then merge equal patterns. Form the symmetric atoms for each \(d\) from its incident \(e\)'s. Atoms with no hit can be omitted. Left and right here are formal copies of these separate lists; this is **not** a coupling law for \(n,n+1\).

Make one decision vertex \(z_{d,e}\) per actual edge. A source-side decision means pay at \(e\), a sink-side decision means pay at \(d\). Add:

* For each \(e\)-atom \(A\), an arc \(A\to\mathrm{sink}\) of capacity \(\mu(A)/H_e\). For each incident edge hit on \(A\), add a hard arc \(z_{d,e}\to A\).
* For each \(d\)-atom \(B\), an arc \(\mathrm{source}\to B\) of capacity \(\mu(B)/H_d\). For each incident edge hit on \(B\), add a hard arc \(B\to z_{d,e}\).

Hard capacities can be any rational bigger than the sum of finite capacities. Fixing decisions forces exactly the hit atoms on the paid side; the unused atoms can be placed to cost zero. Conversely a finite minimum cut violates no hard arc and charges at least each forced hit atom once. Thus the exact minimum equals the least orientation cost. This keeps overlaps of all orders, and identifies an exact rational dual certificate by max flow.

The corresponding fractional cover is no better. If an edge has payments \(x\) at \(e\) and \(1-x\) at \(d\), price each atom by its capacity times the largest payment among its incident hitters. With one common uniform threshold \(s\), orient the edge at \(e\) if \(x\ge s\), otherwise at \(d\). An atom on the former side is charged with probability its maximum \(x\); on the latter side with probability its maximum \(1-x\). Thus the fractional cost is the mean integral cost under this common threshold. Independent thresholds at different edges would not give this identity.

## 3. Infinite exhaustion has no orientation loss

Let \(c_N\) be the optimum for the first \(N\) rules in any fixed enumeration. It is nondecreasing since restriction only deletes possible divisibility hits. Every full orientation costs at least \(\sup_N c_N\). Conversely choose a finite optimizer at each \(N\), and pass to a subsequence on which every fixed edge decision stabilizes (successive subsequences and the diagonal). Each finite restriction of the resulting orientation costs at most \(\sup_N c_N\). The costs of its restrictions tend to its full cost by monotone convergence of the union masses and the nonnegative sums. Consequently the infinite optimum equals \(\sup_N c_N\), and a bounded cut sequence suffices for density. This step needs compactness of the discrete edge choices; unrelated cheap covers at each height need not give a coherent exhaustion.

## 4. Checks and scope

For the pairs \((2,7),(4,7),(19,3),(19,7)\), cut cost is minimized by paying the first two at their \(d\)'s and the last two at their \(e\)'s, splitting the \(e=7\) group. Exact optimum is \(256864/1206975\), versus \(1598/6897\) when all pay at \(e\) and \(41134880714/144530294475\) when all pay at \(d\). This is reproducible by trying the 16 assignments and using inclusion–exclusion \(\beta(S)=\sum_{\emptyset\ne J\subseteq S}(-1)^{|J|+1}/\operatorname{lcm}(J)\). For example the \(d=2\) and \(d=4\) events are nested as multiples; their shared \(e\)-group does **not** pay independent weights.

An infinite separation of the two pure orientations is immediate: choose disjoint prime anchor lists \(E_k,D_k\) with \(\sum_k (1/H_{E_k}+1/H_{D_k})<\infty\); attach to each anchor its own disjoint infinite bag of non-anchor primes with divergent reciprocal sum on the opposite side. Products are all distinct. Pay every edge at its anchor: the group masses equal one, so the bill converges. All-at-\(d\) fails on the \(E_k\) stars and all-at-\(e\) fails on the \(D_k\) stars because \(1/H_p\ge1/p\). This example also has a simpler anchor cover; it tests the cut budget rather than asserting necessity.

## Transfer ledger

Anchor: packing the tagged congruence inside its upward multiples set. Niche: [the archived tournament cut response](session230_creator_grammar_20261109/cut/audit/AUDIT.md) separates a state-dependent cost from its simpler cut shadow; here atom weights give an exact cut with no overlap loss. Wildcard: the current separate/joint marking examples motivate retaining the complete incidence atom, not just single or pair masses. The optimizer applies only to choosing one of the two proved harmonic bounds. It is not a characterization of density, and the unrestricted problem remains open.
