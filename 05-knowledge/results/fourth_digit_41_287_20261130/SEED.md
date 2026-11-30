# The fourth digit at the actual height-25 seed

**FINITE-EXACT witnesses.** Use the same representatives on the first three levels as in the [earlier labelled chart](../h25_children_f1_hecke_20261130/CHILDREN.md). Write \(d=(h-25)/2\). The two children of \(d\) have labels \(2d,2d+1\). In the following table each lower child is obtained by reversing the indicated comparisons in its ten-vertex parent and adding vertex 10. A set bit in column \(x\) means that vertex 10 beats that old label. A further vertex, with outgoing mask \(y\), then gives **exactly seven times** the height. Deleting that vertex recovers the exact lower child with every arc intact. The last column counts reversed prescribed comparisons relative to the original *partially filled* matrix at the child address.

| \(d\) | Parent \(h\) | Child \(h'\) | \(7h'\) | Old pairs to reverse | \(x\) | \(y\) | Matrix disagreements |
|---:|---:|---:|---:|---|---:|---:|---:|
|8|33|41|287|28|992|1760|3|
|9|33|43|301|39|508|308|5|
|10|35|45|315|34|940|252|4|
|11|35|47|329|14, 37|1004|482|4|
|12|37|49|343|26|1022|120|6|
|13|37|51|357|24|748|767|6|
|14|39|53|371|34|1005|1468|5|
|15|39|55|385|34|494|938|6|

For example, “14, 37” means reverse the arcs on \(\{1,4\}\) and \(\{3,7\}\). The values of \(H\) follow by an independent endpoint subset recurrence. Every listed parent also has the required sibling on the very same board. The addresses 14 and 15 are both children of 7. Moving from address 7 to 8 switches to the other half of the list and is a separate edit problem. [Replay](seed_moves.py)

There is a stronger labelled fork starting at 33. On its ten-vertex board adjoin a vertex \(y\) with outgoing mask 486. This produces 231. For the left branch reverse \(\{2,8\}\) on both boards and add \(x\) beating the old vertices in mask 484. For the right branch reverse \(\{2,4\},\{3,9\}\) on both and use mask 500. On the upper branch also orient \(y\to x\) in each case. The outcomes are precisely \(41,287\) and \(43,301\). All old incidences at \(y\) survive. Deleting the same \(y\) before or after taking either branch gives the same labelled lower board. This strengthens the separate existence of the two sevenfolds.

## A sharp obstruction at 35

**PROVED using a finite census.** No tournament of height 35, of any order, can become a tournament of height 47 by one vertex insertion and at most one old-arc flip. The row for \(d=11\) attains the minimum of two old flips with one insertion. If the single flip is incident to the new vertex, its effect can be included in the insertion itself.

To prove the lower bound, flip first, then insert. The intermediate height is at most 47 by monotonicity under insertion. Record a tournament by the ordered list of its nonsingleton strong components up to isomorphism, dropping all singleton positions. Heights multiply on this list. A deletion either leaves the list unchanged or deletes a vertex of one listed component and replaces it by the resulting list. A flip internal to a component similarly replaces it. A flip between two different components can be read in reverse as an internal flip of the merged component, except when the endpoint vertices are just two consecutive singletons that switch order. In detail, a surviving forward path between the reversed endpoints places them on a cycle after reversal. If no such path exists, both old components were singletons and had no component between them. The unchanged strong components outside the affected interval maintain their order. These rules include every actual transition regardless of the omitted singleton positions. The finite lists suffice since a strong component of order at least nine has at least 75 paths. [THM-1370, all-order height gaps and strong-order bound](../../../01-canon/theorems/THM-1370-h-spectrum-omits-7-21-all-n.md) · [Earlier component census](../h23_sevenfold_flip_return_20261130/return23.py)

The intermediate heights reachable in this enlarged description are

| Starting operation | Possible intermediate heights \(\le47\) |
|---|---|
| Keep or flip at 35 | 11, 15, 17, 19, 27, 29, 33, 35, 41, 45 |
| Delete from 47 | 1, 17, 23, 47 |

The common scalar 17 has a different six-vertex core on either side. Both cores have sorted outdegrees \(1,1,2,3,4,4\). Their single-vertex deletion heights are respectively \(3,3,5,5,9,9\) and \(1,1,9,9,9,9\). Thus neither a scalar match nor an outdegree match permits the two moves to compose. The verifier enumerates the strong representatives, their ordered products within the height bound, and both mutation relations. [Obstruction checker](obstruction.py)

Run the following from this directory. The census uses nauty's `gentourng`.

~~~sh
python3 -B seed_moves.py
python3 -B obstruction.py
~~~
