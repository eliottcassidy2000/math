# Eight interval attempts remain sharp with exact integer reports

The [seven-cut strategy](https://github.com/eliottcassidy2000/math/blob/1e39fcc500f8b2ae16694775a2b9574b139239b6/research/gilbreath-two-million-seven-cut-adaptive-mixed-faults.md) gives an eight-attempt upper bound against one silent wrong report and two announced erasures. The lower bound is global over arbitrary interval endpoints, even if the oracle reports the entire integer sum rather than a match bit.

Use the 52 **actual bad tapes** and the exact-sum response partitions in [Gauss's one-lie/one-erasure replay](https://github.com/eliottcassidy2000/math/blob/9d5779109226219bac7627d8ca75788327a1e685/research/gauss-gilbreath-two-million-distinct-interval-one-lie-one-erasure.md). They fix every block outside the three named blocks to the actual options. Hence every cut outside their eight interior positions has displacement zero on every witness and may be treated as neutral. The exact-sum lower model grants up to eight distinct copies of each neutral-to-interior response type, more than enough at seven attempts; each interior pair counts just once physically. Integer sums outside the list of truthful responses have the empty response mask.

For reproducibility, use the final exact-sum block of Gauss's replay, without changing rows, P, the query capacities or the state transition. Replace its last assertion with:

```js
if(exact(full,0n,1,2,U,7))throw Error("unexpected seven-attempt strategy");
```

One may use the stronger stopping check below; it left 1,546 distinct failed nonterminal states with the original query iteration order. It removes state (actual lie remaining a, bad zero-lie mask b0) when the adversary can erase e more reports, leaving insufficient nonerased queries to separate the actual tape even from a single surviving bad state.

```js
if(t<=e || t-e<=a+(b0?1:0))return false;
// using this check in place of the earlier resource test:
// if(exact(full,0n,1,2,U,7)||seen.size!==1546)throw Error(seen.size);
```

Why the check is valid: pick any bad state in b0 if one exists (it retains its one lie), otherwise one in b1 (its lie has been spent). On the current transcript the true and chosen bad state have independent remaining lie budgets. Erase the next e available attempts. On every nonerased attempt whose honest answers differ, return either honest answer, charging a lie to the other state. At most a+1 or a such answers can be needed under the tested budget, so there is a common transcript regardless of the adaptive schedule.

For the upper bound, convert rich answers into the match bit used by the eight-attempt strategy; a corrupt integer can corrupt at most one bit. At the stated finite fixture this yields exactly eight adaptive distinct intervals, versus twelve fixed distinct intervals. It is not a claim about prefix renewal.
