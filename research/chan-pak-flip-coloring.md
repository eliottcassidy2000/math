# The only two planar unit walks for six tournament readings

**PROVED with FINITE-EXACT lemmas.** Let a test at a five-bit mask $m$ read the ordinary Hamilton path count after a newcomer beats exactly the indicated old names. Identify the **entire response function** of the five-name tournament by a fixed list of tests. The [six-versus-seven theorem](chan-pak-natural-count-actions.md) gives six free tests and seven tests if each move changes one arc. The invisible triangle reversals there explain why recovering the labelled tournament is a different task.

Place **all 32 masks injectively** in the Euclidean plane, with every single-bit move of length one. Allow a step when the two placements are at distance one, even when several bits change. A geometric step of Hamming length four still costs four literal arc changes.

* Of 180 separating six-element sets, exactly 120 admit such a planar itinerary in some drawing. Up to relabelling, converse and reversal there are exactly **two** possible six-test walks. Both force a pentagon of unit edges. Every bipartite drawing still needs seven tests.
* Here are the two walks. The last column counts unit edges **in excess of the 80 cube edges**. The bounds are sharp, with three-colorable examples of odd girth three and five respectively.

| masks in order | Hamming lengths | minimum extra edges |
|---|---|---:|
| 3,19,13,5,20,10 | 1,4,1,2,4 | 12 |
| 10,5,13,19,3,20 | 4,1,4,1,4 | 6 |

Thus a triangle-free drawing needs three four-bit jumps to fit six readings. A drawing permitting that itinerary may have triangles elsewhere. We optimize the induced unit-distance graph subject to the displayed walk, without requiring all unit edges to be used.

The [Hadwiger–Nelson six-seven-eight study](../05-knowledge/results/hadwiger_six_seven_eight_20261025/SYNTHESIS.md) uses unit rhombi to classify the seven-image fold of the three-cube. Here collisions are forbidden. The [dyadic odd-girth result](hadwiger-nelson-dyadic-triangle-pentagon-odd-girth.md) implies the seven-test minimum for any drawing over a real number field of odd degree, including rational coordinates. The two real examples realize the same triangle/pentagon split by a different mechanism. Neither the full plane chromatic number nor the Chan–Pak spectrum is determined by these finite walks.

## The obstruction

A simple unit four-cycle in the plane is a rhombus. It follows by propagation through the square faces that the placement, after translation, is the sum of the five selected unit vectors $a,b,c,d,e$ in order of increasing bit index. Injectivity forbids every nonempty signed sum with coefficients in $\{-1,0,1\}$ from vanishing.

Four unit vectors summing to zero cancel in opposite pairs. Indeed a nonzero sum determines the unordered pair of points on the unit circle giving that sum. Consequently a three-bit jump cannot be unit. A two-bit unit jump requires directions at angle $60$ degrees modulo $180$ degrees, up to signs. Two different such index pairs cannot share an index. Otherwise either two directions are parallel or the three directions have a signed zero sum.

**FINITE-EXACT.** For the 932 response vectors, enumerate six-element subsets up to permutations of the five labels and simultaneous complement, which corresponds to reversing the board. Projection must be injective on these vectors. The two orbits have representatives

$$
 S=(3,5,10,13,19,20),\qquad T=(3,5,10,19,22,25)
$$

and sizes 120 and 60. The least total number of individual bit flips visiting the six masks in any order is 9 for $S$, 11 for $T$, with intermediate readings optional. The two jump restrictions already exclude all orders on $T$. Neither orbit includes a complementary pair, so five-bit jumps are irrelevant.

For $S$ set $u=c-b$, $v=a-d$, $w=a-e$. The two-bit jumps have these displacement vectors up to sign. The four-bit ones are

| jump | vector |
|---|---|
| $A$ from 3 to 20 | $u+e-a$ |
| $B$ from 5 to 10 | $-u+d-a$ |
| $C$ from 19 to 13 | $u+d-e$ |
| $D$ from 20 to 10 | $-u+d-e$ |

Several pairs cannot be unit simultaneously. From $D-B=a-e$ we would have $a=e$, $D=a$ or $D=-e$, each a forbidden signed relation. From $D+A=d-a$ we would have $a=d$, $D=d$ or $D=-a$, equally impossible. From $A+w=c-b$ one gets $b=c$, $w=c$ or $w=-b$. Likewise $B+v=b-c$ rules out that pair. Finally $C,D$ unit gives $|u|^2+|d-e|^2=1$, which excludes the jump $u$.

Filter the $6!$ orders using these necessary conditions. Up to reversal only the two displayed walks and $(5,13,19,3,10,20)$ remain. The last is the first under simultaneous swaps of $b,c$ and $d,e$. A four-bit jump gives two unit edges by translating along the untouched coordinate, and a two-bit jump gives eight. The four-bit jumps in each displayed walk have distinct signed supports up to overall sign. This proves the lower bounds. A shortest cube route between the ends of any four-bit jump completes a pentagon.

## Attainment with unit triangles

Take
$$
 b,c=(\sqrt{91}/10,\mp3/10),\qquad d,e=(\pm2/5,\sqrt{21}/5)
$$
and take $a$ to be $e$ rotated clockwise by $60$ degrees. Then $C,D$ are unit by the $3,4,5$ relation, and $w$ is unit. These are precisely the long jumps of the first walk.

## Attainment without unit triangles

Let $r=3/5$, $s=4/5$ and $t$ be a root in $(0.953485842485,0.953485842486)$ of
$$
 60625t^3-30000t^2+26112t-50176=0.
$$
The signs at the endpoints differ. Set $d=(r,s)$, $e=(-r,s)$,
$$
 y=(t+s^2)/(2s),\qquad x=\sqrt{1-y^2},\qquad a=(x,y),
 \qquad z=\sqrt{t/(1-t)}\,(s-y,x),\qquad u=(r,0)+z .
$$
The vector $h=(-x,s-y)$ has square length $1-t$. Thus $h\perp z$ and $|z|^2=t$, making $A,B=h\pm z$ unit. The last requirement $|C|=|(3r,0)+z|=1$ is
$$
 6r(s-y)\sqrt{t/(1-t)}=1-t-9r^2 .
$$
Both sides are negative. Squaring and clearing denominators gives the displayed cubic. Finally, take $J$ to be counterclockwise rotation by $90$ degrees and set
$$
 b=-u/2+\tfrac12\sqrt{4/|u|^2-1}\,Ju,\qquad c=b+u.
$$
These are unit and have the desired difference. This derives the geometry by prescribing the two simultaneous chords and then enforcing the third.

**FINITE-EXACT.** For each construction the [checker](../04-computation/experiments/chan_pak_flip_coloring.py) encloses the coordinates by outward-rounded rational intervals. For every pair of masks it verifies positive square distance and excludes unit distance off the predicted edges. The algebra above proves equality on the required edges. Dotting the mask bits with $(1,1,1,1,-1)$ in the first drawing or $(1,-1,1,1,1)$ in the second, modulo three, gives proper colorings. In the second graph no triangle occurs. Consequently the chromatic number of each graph is exactly three.

Run `python3 -B 04-computation/experiments/chan_pak_flip_coloring.py`. The census keeps only lexicographically least representatives at each prefix length. If a sorted prefix could be reduced, sorting the image of the whole set would give a smaller representative too.
