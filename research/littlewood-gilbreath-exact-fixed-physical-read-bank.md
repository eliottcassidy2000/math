# Exact nonadaptive physical gate bank at every charge cap

In the [fair boundary-spike model](https://github.com/eliottcassidy2000/math/blob/f5b35899d7f3a26f4339a9e223b853350893298d/research/hardy-gilbreath-fair-boundary-read-budget.md), let the horizon be T=2^h, the cooling cap M=K+2, and 1≤K<T. This extends the [adaptive cap-3 and cap-4 calculation](https://github.com/eliottcassidy2000/math/blob/bbf566e5774811bb61362cb25eb37b0e571def2b/research/nemenyi-gilbreath-physical-gate-reads-cap-three-four.md) on the fixed-bank side. No claim about the distribution of consecutive prime gaps is involved.

**Theorem.** The unique inclusion-minimal fixed physical bank attaining full-lookahead survival consists of all moments of degrees 1 through r=min(h,1+floor(log2 K)). Its size is Σ_(j=1)^r binom(h,j). The empty moment (parity of all charges) is unnecessary. In particular cap 4 costs h(h+1)/2 fixed reads against the sharp adaptive 2h−1 for h≥2. At cap 6 fixed cost is cubic in h. The entire tape except the parity read becomes mandatory once K reaches T/2.

Let B be the support of the Newton charge column, using complemented h-bit labels, and A the Newton support chosen for the binary tail. Survival means |A|+2|B\A|≤K. Every |B|≤K is eligible with full lookahead, none larger is, and for |B|=K the only passing choice is A=B. Fair physical inputs are uniform after Pascal inversion, so reaching the full-lookahead probability requires accepting every eligible B. A physical row whose zero-bit set is S returns m_S(B)=Σ_(x∈B) ∏_(i∈S)x_i mod 2, by Lucas's formula and self-inverse binary Pascal transform.

## Necessity: each named moment has a private collision

Fix nonempty S of size at most r. Write Q_S for the coordinate cube consisting of labels supported inside S. It has 2^|S| points, and its moments are zero except for m_S=1: if W⊈S the monomial vanishes, otherwise its sum is 2^(|S|−|W|). When K≤T/2, partition Q_S into two equally large sets and add the same K−2^(|S|−1) labels outside Q_S to each. These labels exist: K+2^(|S|−1)≤T. Both K-charge inputs require different tails.

For K≥T/2 put n=|Q_S| and L=T−K≥1. Pick a K-charge set B whose complement has q=max(1,L−(T−n)) points in Q_S. This is feasible since q≤L and q≤n/2 (use L≤T/2 and n≤T); the rest are placed outside Q_S. Let B′=B△Q_S. Then |B′|=K−n+2q≤K, and B′ has at least one charge outside B. But B requires A=B, which cannot accept B′. In either construction the reports differ exactly at S, so even every other position together cannot replace S in a fixed bank.

## Sufficiency: the omitted parity only hides the zero label

A nonzero binary function orthogonal to every monomial through degree r, including the constant, has support of size at least 2^(r+1). For an elementary proof split by the last bit. If both slices are nonzero, each is orthogonal through degree r−1 (test the last bit times a monomial, then subtract from the sum over both slices); induction gives the bound. If just one slice is nonzero, it is orthogonal through degree r in one fewer variable. Degree zero requires even support; if r reaches the dimension, monomials span all functions, so there is no nonzero example.

If B and B′ yield the same bank answers, their symmetric difference has size at most 2K, and all its positive moments through r vanish. Toggle the zero label if needed to make its size even, leaving those moments unchanged. If r<h, the new size is at most 2K+1<2^(r+1); if r=h, all monomials are tested. Either way the adjusted difference is empty. Thus the transcript determines the nonzero part of B exactly. Use the union of eligible supports in the transcript as A: this adds zero only when a compatible support contains it, so |A|≤K and every eligible B⊆A passes. No parity query is needed.

This is a Boolean-moment and decision-tree distinction, not evidence for a prime model. The coordinate-cube obstruction uses the same face moment cancellation as XOR staircase tilings, but the adaptive savings rely on being able to pick a face after seeing the first reports.

## Finite check

Enumerated all support sizes ≤K for 2≤h≤4 and 1≤K≤2^(h−1) (91,000 eligible inputs counted across budgets). Grouping by the stated bank always yielded a union of size at most K. For each of the 122 compulsory moments across these instances, replayed the private collision against every physical row, including the empty moment. Separately checked the cap-4 two-charge adaptive decoder on all pairs for 2≤h≤8 (43,434 pairs).

## Cap 5 feedback is within two reads of the fixed budget

The [coordinate-cube feedback obstruction](https://github.com/eliottcassidy2000/math/blob/b4d9dee65ca01045ada002ac07e301dc2a1e7093/research/nemenyi-gilbreath-physical-gate-reads-cap-three-four.md#higher-caps-physical-moment-restrictions-force-polynomial-read-depth) gives the leading quadratic term. At K=3 and h≥2 the exact fixed budget is binom(h,2)+h. The optimal adaptive worst-case budget lies between binom(h,2)+h−2 and binom(h,2)+h.

Follow the transcript for the singleton at label zero. For each coordinate pair {i,j}, compare with the three nonzero points of Q_{i,j}. The two inputs differ only at the pair moment, and the sole passing tail for the triple misses zero. Thus every pair must be queried on this transcript.

Moreover if three first moments {i}, {j}, {k} went unread, the triple {e_i,e_j,e_k} would follow that same transcript: it has the same odd parity and the same zero higher moments, and differs in just the three unread first moments. The only tail accepting this triple again misses zero. So at least h−2 first moments must be read, in addition to every pair on this same transcript. This argument does not assume any query ordering, and querying parity does not help.
