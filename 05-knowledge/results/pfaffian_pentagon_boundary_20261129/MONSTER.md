# Eleven as a field for the pentagon

**PROVED**. In the Paley tournament on eleven vertices there are exactly two square-affine-equivariant bijections from its arcs to its directed triangles under which the ten arcs at every vertex give a Petersen disjointness graph. Tournament reversal interchanges the two bijections. One of them takes the five incoming arcs to the five directed triangular faces of an explicit projective icosahedron. The eleven translates of that icosahedron partition the 220 unordered triples of the projective line.

The inheritance is the [Monster prime partition](../monster_levels_square_sum_7_21_20261022.md), the [Pfaffian dodecahedral cover](../tournament_11_plus_4_petersen_pfaffian_20261129/README.md), the [marked Petersen disjointness polynomial](../moore_mazur_contacts_20261129/PETERSEN.md), and the [recorded Hamiltonian count of Paley 11](../fermat_monster_hamiltonian_counts_prime_classes_20261102/README.md). The cover forgets the placement of a triangle's three supporting points. The finite-field model supplies this missing coordinate.

## The arc–triangle correspondence

Let $Q=\{1,3,4,5,9\}=\langle4\rangle$ in $\mathbb F_{11}^{\times}$. Orient $a\to b$ when $d=b-a\in Q$. Associate to this arc the triangle
$$
 F_{a,b}=a+d\{8,9,10\}.
$$
The cyclic orientation follows from the differences $d,d,-2d$, since $-2=9\in Q$. A three-term arithmetic progression in this field has a unique midpoint $c$, and exactly one choice of half-step $d$ belongs to $Q$. Its inverse arc has source $c-9d$ and target $c-8d$. There are 55 progressions. There are also exactly 55 cyclic triples, since each transitive triple belongs to one source and the outdegree is five.

More generally, for any prime $q>3$ with $q\equiv3\pmod4$, the same counts are $q(q-1)/2$ progressions and $q(q^2-1)/24$ cyclic triples. The latter follows by subtracting $q\binom{(q-1)/2}{2}$ from $\binom q3$. At $q\equiv3\pmod8$ the progressions are cyclic, and at $q\equiv7\pmod8$ they are transitive, by the quadratic character of $-2$. Thus **eleven is the unique such prime at which every cyclic triple is an arithmetic progression**.

Write $P_a$ for the ten triples associated to the arcs incident at $a$, and $B_a$ for its five incoming triples. At $a=0$ the incoming and outgoing triples with step $d=4^i$ are
$$
 I_i=4^i\{7,8,9\},\qquad O_i=4^i\{8,9,10\}.
$$
Multiplication of the displayed sets gives $I_i\sim I_{i\pm1}$, $O_i\sim O_{i\pm2}$, $I_i\sim O_{i+3}$, with subscripts modulo five and adjacency meaning disjoint supports. These are precisely a Petersen graph. Translation proves the assertion for every center. The graph has exactly fifteen edges and no triangle or square. The packing weight of $B_a$ is $1+2(5)+4(5)=31$, and that of $P_a$ is $1+2(10)+4(15)=81$. Each two packets $P_a,P_b$ intersect in exactly the triangle indexed by the arc between $a,b$. Every directed triangle belongs to two packets and avoids both of its indexing arc's endpoints.

**Rigidity.** The affine group $x\mapsto vx+w$ for $v\in Q$ is regular on arcs. It is also regular on cyclic triples, by the inverse progression formula. Hence its 55 equivariant bijections are exactly the choices of a seed $S$ at the arc $0\to1$. The incoming and outgoing triples at zero are the rotation orbits of $S-1$ and $S$. For two seeds $U,V$ put
$$
 D(U,V)=\{j\in\mathbb Z/5: U\cap4^j V=\varnothing\}.
$$
An order-five rotation on Petersen, identified with the action of a 5-cycle on the ten pairs of a five-set, has two pentagonal orbits, of complementary steps, joined by a matching. Conversely these conditions give Petersen. Thus one tests exactly
$$
 |D(S-1,S-1)|=|D(S,S)|=2,\quad D(S-1,S-1)\ne D(S,S),\quad |D(S-1,S)|=1.
$$
Of the 55 seeds $S=c+\{-d,0,d\}$ precisely $\{8,9,10\}$ and $\{2,3,4\}$ pass. This last five-element set calculation is reproduced in [paley_packets.py](paley_packets.py). Negation of field points reverses the Paley tournament. Reversing the indexing arc as well sends $S$ to $1-S$, interchanging the two seeds.

**FINITE-EXACT, uniqueness without equivariance.** Among the 55 cyclic triples, each $B_a$ extends to exactly one ten-triple family inducing Petersen, namely $P_a$. At $a=0$, put its five sites $v_i$ in cyclic disjointness order. A possible new spoke endpoint at $i$ must be disjoint from $v_i$ and intersect each of the other four sites. Take one such endpoint at each site and impose disjointness precisely at distance two in the five new sites. These necessary and sufficient tests give one completion. Translation covers every $a$.

The same exhaustive routine, starting with every induced pentagon in the 55-triangle disjointness graph, counts 35,816 pentagons and 18,172 induced Petersens. Each Petersen is counted from its twelve pentagons. Across all choices of its ten sites the minimum number of occupied incoming packets $B_a$ is **four**. Exactly 275 Petersens attain this minimum, with multiplicities $1,2,3,4$ in 110 cases and $1,1,4,4$ in 165. In particular, combining any two or three of the original pentagons can never supply the ten required sites. The equivariant completion uses one whole pentagon and one site from each of five others.

## Why the triangles come from icosahedra

On $\mathbb P^1(\mathbb F_{11})$ use
$$
 T(z)=z+1,\quad r(z)=4z,\quad s(z)=(3z+1)/(z-3).
$$
The determinant-one lifts of the last two maps have matrices $\mathrm{diag}(2,6)$ and $\left(\begin{smallmatrix}3&1\\1&-3\end{smallmatrix}\right)$. The orders of $r,s,rs$ are $5,2,3$. They generate the icosahedral group $A\cong A_5$ by the spherical triangle presentation and simplicity of $A_5$. Its orbit of the unordered edge $\{0,1\}$ gives 30 edges and 20 triangular faces. Their face-adjacency graph is the dodecahedron $G(10,2)$, with an explicit vertex bijection in [monster_clock.py](monster_clock.py). Its five finite cyclic faces are exactly $B_0$. The five through infinity leave as their link the directed pentagon $2,7,8,6,10$, whose arc differences run through $Q$. The other ten faces are finite transitive triangles.

The eleven icosahedra $T^aA\{0,1\}$ partition all triples by their **faces**. Indeed $T^a A$ are distinct cosets, exhausting $\mathrm{PSL}_2(11)$ of order 660. This group is transitive on unordered projective triples. The sharply triply transitive projective linear group has the determinant-square subgroup of index two, and the triple stabilizer contains $z\mapsto 1-z$ of nonsquare determinant. Thus all triples occur in the union of the translated face sets, and $11\cdot20=\binom{12}{3}$ gives unique coverage. Their links at infinity partition all 55 arcs of the Paley tournament, while their finite cyclic faces partition all 55 cyclic triples. The explicit incident-arc formula above matches these two incidence problems.

This projective model also exists **inside the Monster**. A known Monster subgroup is $(\mathrm{PSL}_2(11)\times M_{12}):2$. The relation $rTr^{-1}=T^4$ gives an actual order-five conjugation on its subgroup of order eleven. The projective dual and the Pfaffian cover have the same abstract dodecahedral graph. A labeling choice identifies them. Recovering a six-vertex tournament or a sign for every Pfaffian term from an unlabeled dodecahedron would require additional data. [Primary subgroup construction](https://users.monash.edu/~heikod/files/monster_subs_const.pdf)

## A quantitative obstruction at degree 57

**PROVED.** Suppose a simple 57-regular graph on 3,250 vertices admits an abelian group acting freely with two orbits, each of size $m=1625$. It has at least **133,250** unoriented 4-cycles. If it is triangle-free, it has at least **146,250**. This applies to any abelian group of this order and any edges invariant under its action. In particular, a reciprocal trade that keeps such symmetry throughout and keeps all disjoint triples out must leave at least 146,250 disjointness squares at every 57-regular stage.

Call the layers $U,V$. Each vertex has the same number $k$ of cross neighbors, by transitivity on each layer and by counting crossing edges from each end. Write $s=57-k$ for its internal degree. The internal Cayley generators come in distinct opposite pairs because $m$ is odd, so $s$ is even.

At a vertex $x$ in either layer, two distinct nonopposite generators $g,h$ give a square with vertices $x,x+g,x+g+h,x+h$. There are $s(s-2)/2$ eligible unordered pairs at each vertex. Each square is counted at most four times over both layers, giving at least $ms(s-2)/4$ squares. Thus $s\ge 20$ gives at least 146,250 squares.

For the complementary range, fix $x\in U$. There are $s(s-1)+k(k-1)$ two-edge walks to other points of $U$. They can end at at most $m-1-e$ points, where $e=0$ in general and $e=s$ if the graph is triangle-free, since then no internal neighbor can be an endpoint. Every arrival after the first contributes at least one pair of different walks to that endpoint. Each pair gives a square with $x$ and the endpoint opposite. Summing over the $2m$ starting points in both layers counts a square at most four times. Thus the square count is at least
$$
\frac m2\bigl(s(s-1)+(57-s)(56-s)-(m-1-e)\bigr).
$$
Both choices of the right side decrease for $0\le s\le18$. At $s=18$ they give 133,250 and 147,875, respectively, proving both bounds. Sharpness of either lower bound is open here. The successful Petersen model uses the two free rotation orbits $I_i,O_i$ of size five. Retaining this exact symmetry pattern at degree 57 incurs the obstruction, while graphs with more orbits or a different automorphism structure remain available.

### Keeping only the total of 92,625 edges

**PROVED.** Allow the two layers to have different degrees. At exactly **92,625 edges** every graph with this two-orbit abelian action contains at least **131,625 squares**. Requiring that no three marked cycles be mutually disjoint raises this to **133,250 squares**. Under the additional regularity condition the bounds are the 133,250 and 146,250 above. All four statements allow arbitrary invariant replacements of the edges.

Let $a,b$ be the internal degrees of the layers and $k$ their common cross degree, so $(a+b)/2+k=57$. Both $a,b$ are even. Every orbit of squares contains exactly $m$ squares. The stabilizer of a square acts faithfully on it because the group acts freely on vertices. Its order divides eight by the symmetries of the square, and also divides the odd number $m$.

Work in units of square orbits. For $j=a,b$, the guaranteed number of internal square orbits is $h_j=j(j-2)/8$. Count pairs of two-edge walks with endpoints in layer $j$ as in the regular proof, and divide by two to forget the ordering of the endpoints. The required number of unordered opposite-pair incidences, in units of $m$, is at least
$$
d_j=\tfrac12\bigl(j(j-1)+k(k-1)-(m-1)+e_j\bigr),\qquad
e_j=\begin{cases}j&\text{if triangle-free},\\0&\text{otherwise}.\end{cases}
$$
A baseline internal square contributes two incidences in its own layer. Each additional square can supply at most two incidences in total toward the outstanding demands of the two layers. Therefore, writing $x_+=\max(x,0)$, the number of square orbits is at least
$$
 h_a+h_b+
 \left\lceil\frac{(d_a-2h_a)_++(d_b-2h_b)_+}{2}\right\rceil .
$$
The minimum over $0\le k\le57$ and nonnegative even $a\le b$ with $a+b=2(57-k)$ is **81** without a triangle condition and **82** with triangle-freeness. Both minimum bounds occur only at $(a,b,k)=(18,20,38)$. The optimization and the two regular cases are reproduced in [two_orbit_squares.py](two_orbit_squares.py). In that exceptional profile the baselines are 36 and 45 internal square orbits. At the larger layer there are 1,786 walks to at most 1,604 other admissible points, requiring 91 opposite-pair incidences in orbit units. Its 45 baseline square orbits supply 90. The remaining demand forces at least one more complete orbit.

### Which reciprocal steps create squares?

Write $A,B$ for the symmetric internal step sets of the two layers of an arbitrary finite odd abelian group $G$, and $K$ for the cross steps from the first layer to the second. Let $m=|G|$. Define $u_x=|A\cap(A+x)|$, $v_x=|B\cap(B+x)|$, $c_x=|K\cap(K+x)|$, and $z_x=|A\cap(B+x)|$. Triangle-freeness is equivalent to $u$ vanishing on $A$, $v$ on $B$, and $c$ on $A\cup B$. Each assertion follows by choosing an edge of the triangle inside one layer.

The number of squares divided by $m$ is exactly the sum of the following six contributions.

| Layer pattern in cyclic order | Square count divided by $m$ |
|---|---|
| Four vertices in the first layer | $\tfrac14\sum_{x\ne0}\binom{u_x}{2}$ |
| Four vertices in the second layer | $\tfrac14\sum_{x\ne0}\binom{v_x}{2}$ |
| Alternating layers | $\tfrac12\sum_{x\ne0}\binom{c_x}{2}$ |
| Three vertices in the first layer | $\tfrac12\sum_{x\ne0}u_xc_x$ |
| Three vertices in the second layer | $\tfrac12\sum_{x\ne0}v_xc_x$ |
| Two adjacent vertices in each layer | $\tfrac12\sum_xz_xc_x$ |

For the first five entries choose opposite vertices in one layer at displacement $x$ and count common neighbors in the prescribed layers. For the last entry orient an internal first-layer edge of step $g\in A$ and a parallel traversal of a second-layer edge of step $h\in B$. The two cross steps must differ by $g-h$. Each square occurs in both directions, giving the last factor $1/2$. The formula gives the complete square change of any pair-preserving trade in this symmetry class by differencing the six terms. The $x=0$ term alone shows that one shared pair of generators $\{\pm g\}\subseteq A\cap B$ creates at least $m|K|$ squares with two adjacent vertices in each layer, in addition to all internal squares. At $k=38$ that is an additional 61,750. The script also checks every layer pattern directly in all 512 choices of steps on two copies of the cyclic group of order five.

## The prime partition and the fifth return

Use $R=|M|/|B|$. Because the involution centralizer in $M$ is $2.B$, the $2A$-class index is $I=R/2$. The group orders give the following partition of the first 25 primes. [ATLAS Monster](https://brauer.maths.qmul.ac.uk/Atlas/v3/spor/M/) · [ATLAS Baby Monster](https://brauer.maths.qmul.ac.uk/Atlas/v3/spor/B/)

| Primes | Valuations in the order quotient |
|---|---|
| $2,3,5,7,11,13$ | $5,7,3,4,1,2$, respectively |
| $17,19,23,31,47$ | Common, all valuations cancel |
| $29,41,59,71$ | Monster only, all valuation one |
| $37,43,53,61,67$ | Outside the Monster below 71 |
| $73,79,83,89,97$ | First five primes after 71 |

The literal valuation chain $13\mapsto2\mapsto5\mapsto3\mapsto7\mapsto4$ stops at a composite, while $11\mapsto1$. There is a precise way to bring eleven back in. The products of the first six valuations of $R,I$ are respectively $840=8\cdot105$ and $672=32\cdot21$. For a cyclic group $C_p$ of prime order, the power maps $x\mapsto x^{840}$ and $x\mapsto x^{13^2}$ agree exactly when $p\mid840-13^2=671$. The power $672$ acts as the identity under exactly the same condition, since $672-1=671=11\cdot61$. At eleven, both $840$ and $13^2$ act by the fourth power, of order five. At 61 they act by the 47th power, of order three. Eleven is uniquely distinguished by the requirement that both act by the fourth power, since $\gcd(840-4,13^2-4)=11$. This gives a typed $13^2\mapsto4$ return on $C_{11}$. The original integer valuation graph still ends at 4.

There is an independent reason that the pentagonal parameter is eleven. Put $\phi=(1+\sqrt5)/2$. Then $\phi^5-1=5\phi+2$ has norm $-11$. In odd prime characteristic a golden root of order five can therefore occur only at eleven. In $\mathbb F_{11}$ the roots are $4,8$, with orders five and ten. The factorization $F_{10}=F_5L_5=5\cdot11=55$ uses the same Lucas norm as the pentagon action and gives the exact number of arcs and cyclic triples above. This is a group action and a counting identity. It places no restriction on arbitrary tournament Hamiltonian counts beyond its explicitly marked families. The inherited full Hamiltonian count of this host is 95,095. The degree-57 square-free realization, where 3,250 cycles would all share one prescribed disjointness geometry, remains open.

Run `python3 -B monster_clock.py` and `python3 -B paley_packets.py --all` in this directory. Both use only the Python standard library.
