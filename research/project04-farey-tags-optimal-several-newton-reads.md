# Exact several-read tradeoff for named Newton companions

The [Farey companion slots](https://github.com/eliottcassidy2000/math/blob/b68a11dfb4f476f33bdbda6fbab15d9b2bf8ffcc/research/project04-named-newton-farey-companion-rank-law.md) allow multiple factors in a fractional channel by binary multiplicities. What if there are M Newton reads rather than just one? In this model assign every named factor to **one** numbered read. Factors have common degree d; each read is its own free module. Then both the exact minimum total rank and the exact minimum possible largest rank have a simple form.

Let c_j be the nondecreasing slot list b·2^a with φ(b) copies for every b≥1 and a≥0, and put S(n)=Σ_{j≤n}c_j, S(0)=0. Write g=Mq+v, 0≤v<M. The two optima are
```
minimum total rank   = d[(M−v)S(q)+v S(q+1)],
minimum largest rank = d S(ceil(g/M)).
```
The same bank simultaneously attains both.

**Proof.** With g_i names assigned to read i, its rank cannot be less than d S(g_i), by the single-read law. If g_i≥g_j+2, moving one name from i to j does not increase the total: c_{g_i}≥c_{g_j+1}. Repeating balances the loads. The largest group in any partition contains at least ceil(g/M) names, so its one-read lower bound proves the maximum-rank assertion as well. Cheapest slots in every balanced group give the construction. For a ramification index E just replace c by the [hybrid slot list](https://github.com/eliottcassidy2000/absolute-shtuka/blob/27c8eeb5f5c8b7f0e4db78412e978124626c12ab/notes/project04-named-newton-hybrid-companion-ramification.md), with each slot available E times.

For fixed E and g/M→∞, total rank is asymptotic to (π/3)d g^(3/2)/sqrt(ME), and largest rank to (π/3)d (g/M)^(3/2)/sqrt(E). If ME≥g exact minimum total is already dg, since each read has E distinct rank-d tags. Thus coefficient ramification and numbered read multiplicity are interchangeable in total *slot availability* for disjoint assignments, but not in peak read size or in whether one changes base.

This prices the disjoint-group model only; it does not claim a lower bound for coded schemes where a named factor appears in several reads, or a global shtuka construction.
