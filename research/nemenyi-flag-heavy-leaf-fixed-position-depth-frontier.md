# Exact height frontier with an interior heavy leaf

The [endpoint depth–spread law](https://github.com/eliottcassidy2000/math/blob/0648de5799063baa560b14c041158d8cdb93f876/research/hardy-flag-heavy-leaf-exact-depth-spread-frontier.md) allows the heavy flag first or last. For a fixed interior position, the two sides compete for the same dyadic sibling capacities.

Let there be l unit flags before a heavy flag of gap M and m−l after, with distinct named lines in a plane, M≥m, and height cap H with m+1≤2^H. Set N=2^H−1. For a capacity B (a nonnegative integer), put k=popcount(B), ε=B mod 2. Define R(B,n) as the greatest r for which some j∈{0,…,ε} satisfies

    j≤r≤k−ε+j;   r≤n;   r≡n (mod 2);   n≤B−r−ε+2j.

The minimal final spread is exactly

    M − max_{l≤b≤l+N−m} [R(b,l) + R(N−b,m−l)].

For each b at most two rounded ceiling tests per side are needed (one for each j). It is enough in every term to take r as the greatest integer of parity n below min(k−ε+j,n,B−n−ε+2j), rejecting that option if r<j.

## Proof

Follow the heavy path in the complete ordered height-H board and write b for the number of slots to its left. The capacity of the sibling at level i from the bottom is 2^i; it goes on the left exactly for the corresponding 1 bit of b. The intervals on the two sides therefore have distinct dyadic capacities with totals b and N−b. Each empty sibling can be deleted and its unary vertex suppressed; this operation only reduces height. Conversely any ordered height-H binary bracket embeds into such a board, and empty extra levels beneath the heavy leaf are harmless. Thus the possible b are precisely those providing both sides enough slots.

A nonempty sibling of n_i unit leaves contributes n_i mod 2 to the reduction in heavy spread. The same holds for an empty sibling with contribution 0. Indeed two positive non-heavy child gaps are both 1 and on different lines; they subtract to zero, while combining 0 with 1 keeps the unit; named positive lines from disjoint subtrees never coincide. The heavy line retains its mark until a possible final zero because M≥m. Thus it suffices to maximize the number of odd sibling sizes.

For a side with capacity integer B, choosing r odd siblings of which j are the singleton-capacity bin costs a minimum occupancy r. The maximum occupancy is B minus one for each of the r−j odd even-sized bins and minus one if the singleton bin is even, giving B−r−ε+2j. Each selected basket of parities yields a step-two interval of possible total occupancies; convolution of these intervals gives every admissible total of its parity. The inequalities are therefore necessary and sufficient, and an ordered subtree can realize any permitted positive number of leaves up to its capacity. Each side uses the next consecutive block of leaves in the order dictated by its sibling intervals.

For H=5, m=27 and the heavy flag first, one cancels five units. At either center position l=13 or 14, only three can be canceled, with identical height and vacancy budget. Independent recursion over the size of the sibling at the root checked all 11,050 position/size/height triples through H=7. This is a marked finite-bracket constraint, not arithmetic descent.
