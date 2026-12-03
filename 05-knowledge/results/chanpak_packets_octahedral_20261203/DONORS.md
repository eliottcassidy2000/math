# Exact paired-target obstruction and the order-eight prime switches

Fix two strong tournaments on the same sites that differ at one arc. For a mark $u$ require that their common height $a$ and split response $b$ agree, while the ending count rises from $e-d$ to $e$, with $d>0$. The split response sums the number of paths starting at $u$ on a piece over every piece containing $u$, weighted by the path count of its complement. This is the balanced donor in the [one-contact construction](../chanpak_endpoint_product_tournament_switch_20261202/README.md). If a receiver has height $h$, marked starting count $s$ and reversed split response $r$, the physical one-arc drop is
$$
ah+br-es+ds\ \longrightarrow\ ah+br-es.
$$
The receiver can vary between the two target experiments. Holding the actual donor and its strictly positive marked product fixed requires the same $s$ in both.

**PROVED with finite exact base.** Eight is the least donor order allowing a positive balanced drop onto 211, and also the least for 421. For **either** $p=211$ or $p=421$, no donor at any order makes simultaneous drops onto $p$ and $7p$ using the same positive product and this one-contact construction. A reducible donor attaining a prime reduces to its final strong component with the same signature and a strong partner. [Reduction for reducible donors](REDUCIBLE.md)

## Physical witnesses at the first donor order

Bitmasks below are lexicographic on unordered pairs of sites starting at zero; a set bit gives the win to the larger site. In each witness change donor pair $(0,2)$, keeping the single reversed cross-contact to the receiver mark in place.

| Physical drop | Lower donor mask | Upper mask | $u$ | $(a,b,e,d)$ | Receiver $(h,r,s)$ |
|---|---:|---:|---:|---|---|
| $215\to211$ | 72,097,921 | 72,097,923 | 3 | $(73,144,6,4)$ | Singleton $(1,1,1)$ |
| $423\to421$ | 72,089,604 | 72,089,606 | 7 | $(73,73,17,2)$ | Directed triangle $(3,3,1)$ |

Both products have actual disjoint, unchanged marked factors. At donor subset mask 62, vertex 1 starts four Hamiltonian paths in the first example. At subset mask 27, vertex 1 starts two in the second. The receiver mark starts one in each case. Direct subset recursion on the complete activated hosts independently verifies all four heights. The [lower-order classification](PAIRS.md) excludes both primes for all strong donors through seven. Orders through four admit no positive balanced marked edit, as the [small-donor check](../chanpak_marked_product_switch_20261202/one_arc_check.py) shows.

## Two different donors with exactly the same marked product

**PROVED by construction.** The prime $421$ and its sevenfold $2947$ do admit balanced single-arc drops with identical marked factors, $4\cdot1$, using **two different eight-site donors**. Both left factors occur on the same labelled subset mask 55 (vertices 0, 1, 2, 4 and 5).

| Drop | Upper and lower donor masks | Donor mark | $(a,b,e,d)$ | Receiver | Four-start donor mark |
|---|---|---:|---|---|---:|
| $425\to421$ | 176,178,065 to 176,177,809 | 6 | $(219,239,37,4)$ | Singleton $(1,1,1)$ | 4 |
| $2951\to2947$ | 54,804,616 to 54,542,472 | 7 | $(87,88,36,4)$ | Five sites, mask 516, mark 4, $(9,25,1)$ | 0 |

In each row the flip changes one donor arc outside the indicated induced subboard or with an end outside it. All its four marked paths persist and the other marked factor is the receiver's one starting path. Substitution gives $219+239-37=421$ and $87\cdot9+88\cdot25-36=2947$. A direct count on the nine- and thirteen-site hosts gives both upper heights as well. Hence requiring the same literal donor, or requiring the same values of the marked factors, has genuinely different consequences at this particular prime.

One can even keep the isomorphism type of the marked four-start factor identical. In the first donor use the vertex order $(2,5,6,3,0)$, and in the second use $(0,5,6,2,4)$. Both induce backward mask 952 on five sites with the first vertex marked. Its four starts survive each edit. For these witnesses, the labelled triple-cut entropies and a calibrated arc determine the donor and its unique target switch. [Entropy-based recovery and the converse ambiguity](ENTROPY.md)

## Absolute landing determines the two possible receivers

For any positive $s$ the mark is in the receiver's first strong component $C$. Deleting the subsequent components divides $h,r,s$ by their common suffix height. Thus this suffix height divides the absolute landing. Moreover $b\ge a$: split each Hamilton path immediately before $u$ to inject it into the split-response objects. The dual argument gives $r\ge h$, and $e\le a$, $s\le h$. The landing on $C$ is at least $aH(C)$. For the two targets it suffices to consider donors of order at least eight by the earlier result, so $a\ge45$. At a prime landing the suffix consequently has height one. At the landing $7p$, a suffix of height $7$ is impossible, one of height $p$ would leave the primitive landing $7<45$, and one of height $7p$ would leave one. Both suffixes can therefore be deleted with no change of the marked counts.

The larger receiver then has $h\le\lfloor2947/45\rfloor=65$. Every strong component of order at least nine has height at least 75. Enumerating all possible rooted strongly connected receivers with $h\le65$ therefore permits **arbitrary receiver orders** in the resulting exact inverse. [Strong floor and its dependencies](../chanpak_gluing_targets_one_vertex_20261116/TARGET_MAP.md)

At order eight, enumerate every strong donor of height at most the prime target and every eligible rooted receiver. For the lower prime 211 there are 27 matches before checking the physical flip, and for 421 there are 47. These count rooted donor representatives together with distinct receiver triples $(h,r,s)$. Exactly one marked flip choice survives at 211, and two at 421. None of them extends to $7p$ with the same $s$. The arc choices are counted on one representative per ordinary class. Only existence is used in the proof.

At donor orders nine and above, $a\ge75$ and $a$ is odd. Write $(h,r,s)$ and $(h',r',s)$ for the lower and upper-scale receivers. Eliminate $e$:
$$
a(h'-h)+b(r'-r)=6p,\qquad e=(ah+br-p)/s .
$$
Loop over $75\le a\le p$ odd, the finite list of receiver triples, $ah\le p$, $ah'\le7p$, integral $b\ge a$ and $0<e<a$. Strictness $e<a$ holds because every vertex of a nontrivial strong tournament can end a Hamilton path, by cutting a Hamiltonian cycle. No equal-response pair in the list satisfies the first equality. For every other pair calculate $b$ by division. The exact surviving signatures for **either** prime are
$$
       a=3e,\qquad b=p-2e,\qquad e\text{ odd},\qquad 25\le e\le p/5 .
$$
There are nine possibilities at 211 and thirty at 421. Conversely, every physical balanced donor on this list works. Take a singleton at the lower scale and the four-site strong tournament represented by mask 6, mark 0, at the larger scale. Their profiles are $(1,1,1)$ and $(5,7,1)$. The two landings are $a+b-e=p$ and $5a+7b-e=7p$. Thus an actual coefficient triple alone suffices; its permitted positive loss $d$ can be arbitrary.

## Exhausting the surviving donor orders

At 211 the largest candidate height is 123. The order-ten strong floor is 125. Among all 178,133 ordinary strong nine-site classes, exactly one rooted board has the required signature. It is mask 17,179,869,260, mark 8, with $(a,b,e)=(111,137,37)$. Just two arc reversals preserve $a,b$, at lexicographic bit indices 8 and 21, and both keep $e=37$. This rules out every strong donor for the paired 211 target.

For an **individual** landing on 211, the same finite check identifies the only positive marked switch after removing neutral padding. At order at least nine the donor has $a\ge75$, hence $h\le211/75<3$ and the reduced receiver must be a singleton. At orders nine and ten one need only test $a+b-e=211$ with $a\le211$. The complete low-height catalogue gives four such roots at nine and zero at ten; none of the four has a reversal preserving $a,b$ and decreasing $e$. The order-eleven strong floor is 225. Combined with the eight-site census, every positive drop onto 211 in this architecture therefore has product $4\cdot1$ and is the displayed marked eight-site switch up to relabelling and removal of transitive padding.

At 421 the largest candidate height is 249 and the order-twelve strong floor is 375. The order-nine census contains no possible rooted donor. The low-height extension census through orders ten and eleven and its neutral-flip test complete the remaining cases. The separate [finite search and receipts](EAR-CERTIFICATE.md) give the one candidate root at ten and the empty last order.

Run **python3 -B donors.py** from this directory, using nauty's gentourng and a C++17 compiler. This checks the finite receiver inverse, all eight-site candidate flips, the full activated prime witnesses and every nine-site root. [Search](donors.py) · [Rooted subset recursion](donor_profiles.cpp)
