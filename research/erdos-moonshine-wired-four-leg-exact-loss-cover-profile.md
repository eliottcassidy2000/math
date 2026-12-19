# Exact binary loss for the wired four-leg construction

For [the wired exact-cover reduction](moonshine-wired-polarization-zero-loss-np-complete.md), the optimal binary polarization loss for a *fixed assignment of the element units* is
```
V = max(n_1, (2 n_1 + n_2)/3),
```
where n_j counts named triples receiving exactly j of their three element units. The second number is the number of occupied rows beyond q. Minimize this expression over the allowed element assignments to get the exact board optimum. In particular, if tau is the minimum size of a cover,
```
tau - q <= V_opt <= 3(tau - q)/2,
```
and the factor 3/2 is asymptotically sharp. The original exact-cover decision remains NP-complete; the formula prices the loss rather than finding the best assignment in polynomial time.

## Proof

There are m rows of size four, 3q element units going to their allowed triples, q universal units, and m−q universal legs of size four. Fix the element assignment, then distribute the q universal units. Write r_i for the remaining capacity in row i. For a size-four column its binary valuation is the sum of the binary digit counts of its cells, minus one. Subadditivity of digit count bounds the total loss below by
```
sum_i popcount(r_i) - (m-q).
```
This is attained for any residual vector. Split each r_i into its distinct binary chunks, and group those chunks into bins of size four. Send chunks of size four directly into their own bins. Pair any remaining size-two chunks, supplementing an odd leftover with two of the unit chunks, and group remaining unit chunks in fours. Divisibility of the total by four ensures there are enough unit chunks and no remainder. Every bin is one universal leg. No intra-row carry is introduced, because the original chunk sizes in any row were distinct.

Initially, before the q fillers, the capacities for occupancies 0,1,2,3 are 4,3,2,1. Their summed digit count is m+n_1. One filler can reduce digit count by at most one, which gives V>=n_1. Also every occupied row competes for the same element budget: if k=n_1+n_2+n_3 rows are occupied, at most m−k of the size-four legs can stay unsplit; k−q must split, each costing at least one. Since 3q=n_1+2n_2+3n_3, this gives the other bound.

For equality, first fill all n_3 rows of capacity one, using n_3<=q fillers. Put B=q−n_3=(n_1+2n_2)/3. If B<=n_1, use all B fillers on separate capacity-three rows (3→2); every filler saves one digit and V=n_1. Otherwise give each capacity-three row one filler and spend the remaining B−n_1=2(n_2−n_1)/3 fillers in pairs on capacity-two rows (2→0). This is an even integer because q is integral, and there are enough rows. The total is V=B=k−q in that case. Hence the formula.

A minimum cover yields an assignment using exactly tau rows, since fewer occupied rows would be a smaller cover. Its n_1<=3(tau−q)/2, proving the upper bound. For comparison, take the four triangles {a,b,c_i}, i=1,...,4, sharing the same edge {a,b}. Each private element c_i is forced to its own row. Within one copy the only possible nontrivial load profiles are (3,1,1,1) and (2,2,1,1). Use the latter. Thus one copy gives V=2 and tau−q=2, so a four-page book by itself is **not** a sharpness example: the two common elements can be assigned to different pages.

The sharp examples instead use many leaves on one shared edge **with the allowable degree stated correctly**. For m triples on one spine, m+2=3q, the least n_1 is m−2 (assign the two spine elements to distinct rows), and tau−q=2(m−1)/3. Hence V_opt=max(m−2,2(m−1)/3), and the ratio tends to 3/2. Thus 3/2 is sharp without an occurrence bound, while occurrence at most four does not follow from this example. This is a triangle-book mechanism in the sense of [Erdős #600](https://www.erdosproblemaday.com/problem/600), not a construction proving any fixed-book extremal gap.

An independent residual-capacity dynamic program replayed all 629 load profiles with 1<=m<=12 and 3 dividing the total element load.
