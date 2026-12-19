# The eight-support parity fan-in bound cannot remain sharp at distance 29

The [sharp parity augmentation through distance 24](https://github.com/eliottcassidy2000/math/blob/7b1f33898d5a5343819bea933b2f8fb5a87a2270/research/gilbreath-cap-twelve-sharp-parity-augmentation.md) has eight disjoint difference supports $G_j$ with sizes $3,3,4,4,7,7,12,12$. They force total fan-in at least $B(D)=\sum_j(D-|G_j|)_+$. For every $D\ge29$, the same source family needs at least
$$
B(D)+2\left\lceil\frac{D-28}{2}\right\rceil
$$
fan-in, regardless of the number of extra reported parities. The bound does not claim attainability or classify distances 25 through 28.

Write $U=\bigcup_jG_j$. Two actual difference supports are
~~~
A  = [35,36,38,39,40,42,43,45,48,49,50,52,53,54,95,96]
B  = [35,36,38,39,40,42,43,45,48,49,50,52,53,54,56,57,59,61,64]
A' = [68,69,110,111,112,114,115,116,119,121,122,124,125,126,128,129]
B' = [100,103,105,107,108,110,111,112,114,115,116,119,121,122,124,125,126,128,129].
~~~
Each pair of supports has sizes 16 and 19. The unprimed two meet $U$ in disjoint subsets of the **same** size-seven group: $\{95,96\}$ and $\{57\}$. The primed two do likewise in the other size-seven group, through $\{68,69\}$ and $\{107\}$. Also their outside-$U$ sites are disjoint between the primed and unprimed pairs.

Consider one pair. Its two distance requirements together ask for at least $2D-35$ distinguishing parity reports, counted with multiplicity across the two requirements. Each incidence on the associated size-seven group can pay at most one unit, because the two marked subsets there are disjoint. Incidences elsewhere in $U$ pay none. Outside-$U$ incidences can pay at most two each. The original budget already charges $D-7$ incidences to that group. Thus the additional incidences associated with this side must number at least $\lceil (D-28)/2\rceil$. The same argument pays independently on the other side, since their groups and outside supports are disjoint. This proves the bound. At $D=29$, at least two incidences beyond the eight-group formula are necessary.

The supports can be checked directly by adding the following to the linked parity replay (where P is the list of differing coordinates):
~~~js
const Q=[
[35,36,38,39,40,42,43,45,48,49,50,52,53,54,95,96],
[35,36,38,39,40,42,43,45,48,49,50,52,53,54,56,57,59,61,64],
[68,69,110,111,112,114,115,116,119,121,122,124,125,126,128,129],
[100,103,105,107,108,110,111,112,114,115,116,119,121,122,124,125,126,128,129]
];
if(!Q.every(s=>P.some(p=>String(s)===String(p))))throw Error("missing support");
~~~

The new obstruction uses **overlap outside the original groups**, rather than another packing of disjoint supports. The reports must be independently supplied from the true source parities, as in the original model.
