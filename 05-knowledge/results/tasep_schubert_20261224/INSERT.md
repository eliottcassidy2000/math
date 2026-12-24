# Inserting a 2 by carrying records through the cuts

**PROVED using [the local cut lemmas](LIFT.md).** For any insertion of a 2 preserving the initial 0, each old coefficient injects into a single new coefficient. Different old endpoint pairs have different images.

## Preparing the paths

Work throughout with the reversed ternary word. Let $r,d,Z$ count its 2s, 1s and 0s, and put $b=r+d$ and $K=r+Z$. A 2 is a mark. Start the [diamond test](DIAMOND.md) with all $K$ slots, including fixed initial slots for any zeros before the first mark. Such zeros have to be fixed on any contributing path, and their presence on the bottom of the stack cannot affect matching among later slots.

Use the equivalent schedule below.

1. Erase the zero slots in order of decreasing position, with a deletion $\Psi_q$ at their current slot $q$.
2. For every 1, in order of decreasing word position, take a cut at the number of 2s to its left. Include cut zero, the identity, and also any cuts $r$.

These operations give the same polynomial as in [the graph rule](DIAMOND.md), up to an extra factor $e_r$ per 1 after the last mark. Indeed erasing slots in any order realizes the same specialization of the variables, and the cuts in the second stage multiply by the required prefix products. On an index increasing after $r$, multiplication by $e_r$ increments each of the first $r$ code digits, leaving all remaining digits zero. To see this insert a new minimum in position $r+1$, raising every old value by one. In the [nilCoxeter rows](TWO.md#separation-of-the-simple-generators) the minimum must move right exactly once at the end of each row through $r$. Row $r+1$ can be omitted because the new index is increasing beyond $r$. Erase the forced swaps and decrease remaining swap indices by one to recover the original rows reversibly. Hence extending the old bound on finishes by one for each extra factor, to $b$, preserves every multiplicity and the correspondence of endpoints. We transport sets of paths in the new schedule, with no need to match individual paths across the schedules.

## Pairing the sites

Put the new mark last in its contiguous run of marks. Call the letters strictly following the insertion in the old reversed word the right part. Write $s$ for the number of marks before the insertion, $a_0$ for the number of zeros before it, and $o_R$ for the number of ones in the right part. The insertion slot in the initial permutation is $j=1+s+a_0$. Mark as a list $P$ the original marks at positions at least $j$ and the additional $d$ fixed points $K+1,\ldots,K+d$. These extra positions are auxiliary only.

Each inactive letter in the right part consumes the first still available member of $P$ strictly after it, if any. For a 0 this means the first listed site strictly after its deletion slot, and for a 1 it means the first listed site strictly after its cut. Renumber sites and $j$ after deletions. No inactive letter left of the insertion consumes a site. This rule depends only on the word. Equivalently process the original word with $d$ dummy marks appended. The marks consumed are independent of the order in which the requests are processed. Indeed for two thresholds the smaller threshold either takes an earlier site unavailable to the other, or the requests take the first two eligible for both, with the same rule when fewer than two remain.

At the boundary after all zeros and the ones in the right part, the unconsumed list $P$ has size $f$. Put
$$
 t_0=b-f+a_0-o_R .
$$
Here $s+a_0\le t_0\le K$. For the lower bound, the $o_R$ ones can be matched to distinct dummy marks, so $f\le r-s+d-o_R$. For the upper bound at most $Z-a_0+o_R$ sites are consumed, so $f\ge r-s+d-(Z-a_0+o_R)$. Thus no artificial positions are needed to carry out the actual insertion in the initial alphabet.

Equivalently let $m=Z+d$, let $A_i$ count inactive letters before mark $i$, and let $a$ count inactive letters before the insertion. Processing from the right shows that $f$ is the maximum prefix excess of marks over inactive letters in the right part with the dummy marks appended. Namely
$$
 f=\max\big(\{0,r-s+d-(m-a)\}\cup\{i-s-(A_i-a):i>s\}\big).
$$
This yields $t_0=s+\rho-d$, where
$$
 \rho=\min\big(\{m,a+b-s\}\cup\{A_i+b-i:i>s\}\big).
$$

## Transport to the boundary

Start with $t=t_0$. Leave $t$ unchanged for deletions in the right part. Decrease $t$ and $j$ by one for every deletion before the insertion. For each 1 in the right part increase $t$ by one. Thus $t\ge j-1$ throughout. At the boundary $j=s+1$ and $t=b-f$.

Every listed site is a record relative to the suffix starting at $j$, initially by admissibility and thereafter by the cut lemmas. The old boundary word is supported on $[b]$ since it can reach an allowed finish by upward covers only. The $f$ listed sites are all in $[b]$, thanks to the initial choice $K+d$ and deletion of $Z$ slots. In increasing order their values are therefore at most $b-f+i$ for $1\le i\le f$. Consequently every listed site shifts in the merge of [the local lemmas](LIFT.md), and the weak prefix bound there is just the support bound $b=t+f$.

Apply the local lemmas backwards from this boundary. They pull the weak prefix bound back through all preceding levels and give the required edge between the merges of each adjacent pair, at the new schedule's corresponding deletion or cut. The map is injective at each level.

The merged source is admissible. At the source all listed sites are full records, so the prefix is bounded by $t_0$ itself. Indeed this follows from the weak bound if no listed site shifts, and otherwise the first shifted record is at most $t_0+1$. Thus the merged source inserts the rank $t_0-s$ among the numbers of smaller zero labels at old marks, keeping the zero labels in the same relative order. The rank is in $[0,Z]$, so the dummy fixed points are unchanged. All marks are records. Inversions among zeros remain allowed since the matching of zeros with ones does not change. The rank merge is injective by removing one occurrence of $t_0-s$ from the sorted ranks.

## The remaining cuts

At the boundary the merge takes this form. Insert a slot at $j$, keeping the unlisted entries in place up to the shift of positions. In the slots $j,p_1+1,\ldots,p_f+1$ place the values at the listed sites $p_1,\ldots,p_f$ followed by $b+1$. Continue using this same fixed relabeling through every remaining cut. Each has cut index at most $s$, unchanged on the two sides.

All listed sites now need only be records relative to the suffix from $j$. They remain so because right-hand ascents persist. A right endpoint decreases and cannot drop below an earlier smaller right value, which would block the cover. The old swaps all use positions in $[b]$ since they reach a finish there. For each swap, move its right endpoint by the fixed relabeling. The only reordered pairs of old sites arise when a listed record moves left across smaller unlisted entries, and it still exceeds each of these at every stage. An endpoint moved earlier can only lose potential blockers. When it moves later relative to a listed record, that record is larger than the endpoint's current value and cannot block the cover. The additional value $b+1$ cannot block it either. The new cut thus reaches the prescribed successor.

This last map is injective by undoing the fixed relabeling. The resulting endpoint lies in $S_{b+1}$ and is increasing beyond $r+1$ because its coefficient is positive in a polynomial in the first $r+1$ variables. The image endpoint depends only on the old endpoint and the slot sets. Distinct old paths with the same ends give distinct new paths with the same ends, proving the claim.
