# Two shadow gates with actual contact loss

At maximum degree nine and order at least 40, the following independent marked-center conditions each guarantee a safe ten-set. Free means an edge in no triangle, safe means containing no ambient maximal clique of size at least two.

* **One free neighbor and shadow at most one:** If the total usable contact count is at least one below the sponsor cap, this suffices. In particular, if the free neighbor has exactly one exterior neighbor, it is enough that this outsider also sees **one** nonisolated link site. No additional high-contact outsider is needed. An ambient degree deficit at any nonisolated link vertex also supplies the unit.
* **Two free neighbors and shadow at most nine:** If the usable contact total is at least three below the sponsor cap, this suffices. No placement condition is imposed on those three deficits. The unconditional allowance is [eight](https://github.com/eliottcassidy2000/math/commit/a8b91dbb4cfeda2b265fc29f6d0255757677834e).

For orders above 40 the shadow allowances grow by n-40 with the same usable-contact conditions; the concrete one-exterior-neighbor example is stated at any order at least 40.

## The exact cap

Write T for the t nonisolated link sites, e for their edge count, and U for the outsiders avoiding every isolated site. The [sponsor cap](https://github.com/eliottcassidy2000/math/commit/2415eed5d0c42f791b017326337573dccbc59ed7) under counterexample assumptions is min(t,8)t-2e. The loss is this number minus the actual count of T--U contacts. It is legitimate to work with only 29 or 21 of the usable outsiders respectively; this only increases loss. At t=8 the sponsor cap equals the sum of exterior maxima, so any of the claimed contacts into the shadow or active-site degree deficits incurs the unit of loss.

Use the [two-shore contact ledger](https://github.com/eliottcassidy2000/each-problem/blob/940a9148bc983ab49db263f3c8a3618557cfb822/erdos-151/marked-shadow-distinct-pairs-and-repeat-matching.md). For t=8,u=29,loss>=1, there are 19 aggregate rows; they all have four link edges and 3–6 simple mates. The link is four disjoint edges. For t=7,u=21,loss>=3, there are again 19 aggregate rows; they have four link edges and 4–5 simple mates, and the link is a three-vertex path with two disjoint edges. These counts describe contact budgets, not whole hosts.

Now reserve the actual same-side supports, enumerate the named mixed sets, and test the [joint mate bill with forced triangle and common-partner charges](https://github.com/eliottcassidy2000/math/commit/a8b91dbb4cfeda2b265fc29f6d0255757677834e). The total demand uses the stated loss, but each individual site is allowed its entire sponsor cap in the replay. Thus the certificate covers all ways the missing contacts can be distributed. The six remaining link/simple-width tests all return zero.

[Integer replay](https://github.com/eliottcassidy2000/math/blob/76de122549ec7d9fcee465d127bacf1975bce5d9/research/hadamard_erdos151_one_slot_shadow_and_two_isolates_shadow9_20261214.cjs). This does not settle a one-site shadow with no active contacts or deficit, a nine-site shadow with fewer than three lost slots, or unrestricted Erdős #151.
