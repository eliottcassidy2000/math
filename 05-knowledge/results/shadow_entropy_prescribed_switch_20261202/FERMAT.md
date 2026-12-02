# Prescribing the Fermat prime and its septuple with the same physical arc

**PROVED with finite-exact certificates.** Let $p=65537$. Two strong tournaments use the same six-sample positive $-17$ shadow and the same directed edit inside it. One takes $7\cdot9413$ to $p$, the other takes the prime $459113$ to $7p$. Their starting heights and losses satisfy

| Sites | Starting height | Marked product subtracted | Landing |
|---:|---:|---:|---:|
| 15 | 65,891 | $2\cdot177$ | 65,537 |
| 17 | 459,113 | $2\cdot177$ | 458,759 |

A second solution uses the same shadow and edit with product $2\cdot102$. It gives $65741\to65537$ on 15 sites and $458963\to458759$ on 16. These solutions prescribe both heights at once. The receiver changes between the two targets. The stronger infinite [fixed-receiver family](DONOR-FAMILY.md) uses one receiver and changes only two binary tail words.

## What the entropy table predicts

Use sites $0,\ldots,5$ for six chronological observations seven odd steps apart. The return displacement from $-17$ is multiplied by $z=61090$ modulo 65537. With initial displacement 3 the outgoing row masks are $(28,37,24,2,10,29)$. The forward modular half-circle convention gives the orientation calibration $0\to2$. The attachment site is 3. For a kernel $L$ at that site write $a=H(L)$, $b=R_3(L)$ for its ordered two-path cover count with the distinguished path starting at 3 (other path possibly empty), and $e=E_3(L)$ for its spanning paths ending at 3.

The raw entropy readings on cut masks $10,18,26,28$ are $3,4,2,3$. Together with the calibration they certify
$$
 (a,b,e)=(23,24,8),\qquad (a,b,e)_{\{1,2\}\text{ reversed}}=(23,24,10).
$$
This holds for **every labelled six-site tournament** with those readings. Two of the $2^{14}$ boards with the calibrated orientation have this four-cut transcript. A shortest-transcript test at this sample rules out every choice of three raw readings with that same calibration for the stated two-register triple. The very same four cuts, **without** directional calibration, certify the different, direct $23\to17$ transaction at $\{1,4\}$. The two questions asked of the table select different physical arcs. [Direct Fermat-17 certificate](DIRECT.md)

Here is an algorithm for choosing an arc given the target. Decode the full cut table up to converse by the [signed circle reconstruction](../fermat_signed_collatz_triangle_probe_20261202/ROUND.md), orient its lift with the clock reading, and consider all fifteen pairs. For each compute $(a',b',e')$ on the modified kernel. If the right board $W$ has marked readings $(h,r,s)=(H(W),R'_{w}(W),S_w(W))$, retain the pair when
$$
                       a'h+b'r-e's=N .
$$
On every receiver below this returns **only $\{1,2\}$**. Its old direction is $1\to2$. The physical loss follows because the first two coefficients stay fixed while the ending coefficient increases by two. The shadow sites $\{0,1,3,4\}$ already have exactly two directed Hamiltonian paths starting at 4. They remain induced and unchanged during the edit. The other factor $s$ is a starting-path count on a disjoint induced board. [One-return-arc join identity](../chanpak_marked_product_switch_20261202/ONE-ARC.md)

For a literal oriented attachment, global converse matters. Keeping the receiver fixed and replacing both six-site kernels by their converses gives coefficient triples $(23,75,1)$ and $(23,87,1)$. This makes the same edit increase the joined height by $12r$. Its raw kernel entropy readings are identical. The modular direction supplies the bit needed to decide between the two operations.

## The symmetry behind the cancellation

Let $\sigma=(0\ 4)(3\ 5)$, fixing 1 and 2. Comparing the two shadow matrices entry by entry shows that reversing every arc of the upper board and then relabelling by $\sigma$ gives exactly the lower board. Thus for every number of named path slots there is a bijection on ordered spanning path covers: reverse each path and relabel every vertex. This explains equality of every unmarked path-cover count. At the fixed physical port 3 the involution instead reads the opposite endpoint at 5. In the upper board $R_3=R'_5=24$ while $S_5-E_3=10-8=2$. The first identity cancels the two-path term and the second produces the physical loss. A homogeneous exterior would see the same complete cover polynomial; the exceptional return arc measures the marked difference. [Count-preserving gluing and the limits of topology](../chanpak_relative_euler_witness_gluing_20261202/README.md)

More generally, fix a labelled involution $\sigma$ and ask for tournaments whose converse relabelled by $\sigma$ differs in exactly one arc. A pair of fixed sites necessarily disagrees. A transposed pair necessarily agrees, while other unordered pairs come in two-element orbits that disagree together or agree together. Hence exactly two fixed sites are necessary, and their pair must be the edit. Conversely, for an involution on $n=2r+2$ sites with $r$ transpositions and two fixed sites, set the direction on their pair and on the $r$ transposed pairs freely. Choose one direction on each other two-element pair orbit and set its mate by reversal under $\sigma$. This gives exactly $2^{(\binom n2+r+1)/2}$ labelled tournaments with exactly that defect. For any such tournament $K$, choosing a mark $p$ with $R_p(K)=R'_{\sigma(p)}(K)$ makes a balanced switch with loss $[S_{\sigma(p)}(K)-E_p(K)]S_w(W)$ for every attached rooted receiver. Positivity and the existence of an unchanged induced board realizing the left factor remain additional conditions. The six-site shadow provides both.

## Reconstructing both tournaments

Put all arcs from the six shadow sites toward $W$ except the single arc from its mark $w$ back to shadow site 3. The table gives outgoing masks of a receiver seed with its last site marked. In the single row with $Y=1$, append a new site beaten by every unmarked seed site and beating $w$. With $Y=0$ use the seed itself.

| $N$ | $s$ | Receiver seed | $Y$ | $h$ | $r$ |
|---:|---:|---|---:|---:|---:|
| 65,537 | 102 | 494,284,248,240,481,66,130,290,108 | 0 | 1,003 | 1,812 |
| 458,759 | 102 | 678,956,1016,465,993,840,899,800,513,8 | 0 | 2,917 | 16,362 |
| 65,537 | 177 | 174,412,504,112,481,194,131,8,233 | 0 | 1,093 | 1,757 |
| 458,759 | 177 | 510,1004,824,368,994,448,388,524,640,105 | 1 | 7,903 | 11,615 |

For example the last row gives $23\cdot7903+24\cdot11615-8\cdot177=459113$ before the edit and $458759$ afterwards. Each receiver already has $s$ marked starts in its seed. In particular both factors are visible before any tail is appended. A separate program counts all eight full adjacency matrices by last-vertex subset dynamic programming. Trial division through the square root certifies the displayed primes.

The surrounding construction changes the geometry. Any nonport shadow site beats all of $W$. Together with a cyclic triple in the strong receiver, this gives a forbidden quartet for local transitivity. Only the named shadow subboards in this join are asserted to be sampled windows.

## Putting four chronological boards on one positive orbit

Both the upper six-site board and its balanced lower board occur with their **original time labels** at displacements 3 and 4825. The direct lower board of height 17 occurs at 1846, and the seven-start receiver at 1. The multiplier $z$ has order 65536 since $z^{32768}=-1\pmod{65537}$. Its nonzero displacements form one cycle. A long enough but finite positive $3x+1$ shadow can therefore run through any prescribed ordered list of these windows, allowing another clock period between windows when needed.

For the four specified labelled boards together, the smallest span on the clock of their window-start indices, in any order, is **625 returns**. Start at displacement 42202. Window starts $0,27,440,625$ have displacements $42202,64127,32846,6371$ and realize the balanced lower, direct lower, seven-start receiver and upper respectively. To realize the entire interval on positive integers choose $x=-17+2^{6931}h>0$ with $2^{6931}h\equiv42202\pmod{65537}$. The cylinder for $630$ complete returns has depth $11\cdot630+1=6931$. The replay takes all 4,410 odd steps and checks each resulting board. Over the full period the four boards in the order upper, balanced lower, direct lower, receiver occur 16, 19, 16, 19 times. Trying each of their occurrence positions as a left endpoint proves minimality in this specific four-board problem. [Return cylinder proof](../fermat_signed_collatz_triangle_probe_20261202/RETURNS.md)

## Reproduction

Run from the packet directory. The search accepts an externally specified target and right factor, and constructs the outgoing masks from nauty representatives. On a body $D$, precompute $B_{ij}=\sum_{I\ni i,\,j\notin I}E_i(I)S_j(D-I)$. With $Q$ the out-neighbors of the added apex, split a spanning path there to obtain its count as the sum of $\sum_{i\in Q}S_i(D)$, $\sum_{i\notin Q}E_i(D)$ and $\sum_{i\notin Q,\,j\in Q} B_{ij}$. This lets an entire family of rooted receivers share one set of subset computations. The remaining tail coefficients are given by the [fixed-mark inverse](../chanpak_absolute_entropy_27_31_33/TAIL.md).

```sh
python3 -B donor_check.py --certificate --windows
c++ -O3 -std=c++17 ../chanpak_marked_product_switch_20261202/literal_check.cpp -o /tmp/fermat-literal
python3 -B donor_check.py --emit | /tmp/fermat-literal
c++ -O3 -std=c++17 receiver_search.cpp -o /tmp/fermat-receiver
gentourng -q 8 | /tmp/fermat-receiver 65537 177
gentourng -q 9 | /tmp/fermat-receiver 458759 177
```
