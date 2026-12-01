# Area 840 and simultaneous carries on a primitive three-star Moore panel

**Result.** A single explicit degree-57 rooted panel has three complete matching stars on 3,250 sites. Its based transport generates S₅₆; its 12,489 edges contain no triangles or squares. On the wide version of the table, all 55 candidate third-branch indices pass a strengthened signed-budget test, with integer certificates that account for each modified column separately. Branch 28 actually fills at all 56 sites at once. Once those three stars are frozen, no fourth star can be added to this wide panel, even in a two-coordinate carry relaxation. This is an obstruction to extending one panel, not to the Moore graph.

The arithmetic companion identifies the new area-840 common neighbor as a difference of two of Diophantus's original points. The original three points even have halves on a second, horizontal line.

## 1. Diophantus: two lines, a difference, and an exact dilation

[Book V, problem 8, Heath translation](https://cs.uwaterloo.ca/~cbruni/CO480Resources/references/CO480MayAug2017/arithmetica.pdf#page=216) gives the three area-840 triangles (15,112,113), (24,70,74), (40,42,58). They are all the integer ones: take the smaller leg among divisors of 1680 up to √1680, and check the sum of the leg squares. On the square-sum anchors 3, 3363, 6723, a positive common neighbor z gives roots r₋,r₀,r₊ and a triangle
$( (r_+-r_-)/2,(r_++r_-)/2,r_0 )$.
The roots all have the same parity by their fixed differences, and the area is (6723−3)/8. Conversely the three triangles give z=9406, 2113, 1. For the first, the roots are 112−15,113,112+15.

On E: Y²=X³−840²X, put X=r₀²/4 and Y=r₋r₀r₊/8, with positive sign. In the above order the points P,Q,R are
$(12769/4,1392047/8),(1369,39997),(841,1189)$.
All lie on Y=(147X−121249)/2, so P+Q+R=O. There is a second line before doubling: these are twice
$(960,-14400),(-600,-14400),(-360,-14400)$,
respectively. The three abscissas are 120 times (8,−5,−3); 840=120·7 and 3²+3·5+5²=7².

This second line gives a construction template. For positive a,b,c with a²+ab+b²=c², set T=ab(a+b) and A=Tc. The three points with X=T(a+b),−Tb,−Ta on Y=−T² lie on Y²=X³−A²X. If U=(x,y) is any of them, the exact doubling formula gives
$$
X(2U)=\left(\frac{x^2+A^2}{2y}\right)^2,\qquad
X(2U)\pm A=\left(\frac{x^2\pm2Ax-A^2}{2y}\right)^2.
$$
Thus one horizontal chord constructs three rational square-sum roots on a common AP template. One parametrization takes b=1, c=1+ta, a=(1−2t)/(t²−1), and clears denominators, with 1/2<t<1. The example above is t=2/3. This is a rational construction, not a claim of integrality at unit scale for every parameter.

**The new point is R−Q=−P−2Q**, with positive ordinate and roots (14543,16433,18127)/264 for X−840, X, X+840. It gives the new rational triangle (448/33,495/4,16433/132), still of area 840. The first square scale adding a new common neighbor is the square 132²=(4·3·11)²: the roots of the integer anchor sums at that scale are (14543,16433,18127) and z=211446577. The certificate of minimality does not require knowing the rank. For every 1≤m≤132 factor
$$
(r_0-r_-)(r_0+r_-)=3360m^2.
$$
Retain equal-parity factor pairs and test the third square and z>0. At smaller m only the m²-scaled old neighbors occur. At m=132 exactly the stated new neighbor is added. This extends the [15–112–113 archive](../moore113_farey_elliptic_archive_20261201/README.md).

### Two readings of the prime shapes

In the [old divisor-balance notation](../arithmetic_braids_20260917_divisors.md), D=F−S−U counts nonsquarefree proper divisors minus prime proper divisors. For distinct odd primes p,q,r all different from 3, the profiles for (p,3p,2pqr) give D=(0,−2,−4); for (p,p³,p²qr) they give D=(0,0,0). The last entries have the same number of prime factors counted with multiplicity. Appending a *new* prime to pqr adds eight faces in the full divisor box and no nonsquarefree proper divisors, raising U by one. Appending a *second copy* of p adds only four faces but puts three nonsquarefree divisors below the top without raising U. That is why replacing 2pqr by p²qr changes D by 4. If p=3, the middle entry is p² and D=−1, another way the marked prime can collide with a fixed multiplier.

The square-class test is independent and distinguishes the two triples even after allowing arbitrary rational square scaling. The classes of p,3p,2pqr are independent over F₂ (use valuations at 2,3,p); the classes of p,p³,p²qr span rank two (first two equal, third [qr]). Adjoining the square roots thus gives degrees eight and four respectively under the distinctness assumptions. In the elliptic construction it is the classes of X and X±A, not the classes of the anchor labels alone, that control halving. The exact numerical bridge to the matching panel is 840=15·7·8 and 112=2·7·8: the seven- and eight-sheet trades below use the complementary factors of the 56-slot board. This factorization motivated the trade sizes; the proofs of feasibility are separate.

## 2. A coupled trade, instead of a carry solved independently in each row

Use the rooted tree with 57 branches, 56 slots each, and names star,0,…,55. Normalize star-to-k matchings to the identity. Set F_k:k→0 with F_0=I. A whole third star at b uses G_k:b→k for k≠0,b, plus its already placed matchings to star and 0. Write S=Z/56. The simultaneous constraints are that every F_k and G_k is a permutation, each row of F is Latin, and
$$
\{G_k(x):k\ne0,b\}=\{F_k(G_k(x)):k\ne0,b\}=S\setminus\{x,F_b(x)\}
$$
for every x. These are the two overlapping reduced-transversal requirements from the [preceding carry result](../moore113_projection_third_star_carry_20261201/README.md), now imposed along with the full matching constraints.

Start with b=28 and F_k(u)=u+k. A 54-entry exact-cover witness g in the replay makes both g(k) and g(k)+k permute S∖{0,28}, so G_k(x)=x+g(k) works on all rows. This cyclic base chart alone has imprimitive transport. To repair it, take two columns a,c and choose a divisor h>1 of 56 which divides both c−a and g(c)−g(a). Let U be any union of residue classes mod h. Exchange the F outputs in columns a,c at every input u∈U. At every row with x+g(a)∈U also exchange the G inputs between those columns. Both original inputs are in U or both out. In the former case the composite outputs F_kG_k swap between columns, preserving the entire row and both omitted slots. The input sets and output sets in each modified column are equal before and after its exchange, because both shifts preserve the chosen union up to the same translation. Thus all matchings remain bijections. Disjoint pairs compose independently.

The compact chart uses five pairs. The wide chart uses ten, recorded with their coset counts j in `wide.json`; use residues 0,…,j−1 in each. Both leave shift 1 intact and trade (15,23) on one coset mod 8 and (5,54) on one coset mod 7. After factoring out shifts these give a single 7-cycle and a single 8-cycle. Any block system for a group containing translation by 1 consists of congruence classes modulo a divisor of 56. The first cycle eliminates all but moduli 2,4,8 and the second eliminates those. By [Jordan's prime-cycle theorem](https://arxiv.org/abs/1209.5169) the generated group contains A₅₆, and the odd 56-cycle gives S₅₆. These are based transports, not graph automorphisms. The replay checks the actual radius-two neighborhoods of the graph for repeated routes or triangles. Both panels have 165 interfaces, 226 degree-57 vertices (the root, 57 branch centers, 168 leaves) and 3,024 degree-4 vertices.

## 3. Stronger sum test: preserve each trade's integer margins

In each trade i=(a,c,δ,h,j), let tᵢ be the indicator that column a is used in the traded rows less the corresponding indicator for column c. An excluded column contributes zero. For a prospective third branch k, every row must satisfy
$$
\sum_i\delta_i t_i\equiv k-28\pmod{56}.
$$
A whole branch must use mᵢ=56j/h selected inputs from the traded rows in each nonexcluded column. Write the two required occupancies uᵢ,vᵢ, either mᵢ or zero. For a bag of 56 signatures the necessary exact budgets are
$$
\sum t_i=u_i-v_i,\qquad
\#\{t_i=1\}\le \min(u_i,56-v_i).
$$
For the abstract signatures these budgets are sufficient to assign both binary indicators: a +1 uses only the first column, −1 only the second, and uᵢ−#(+1) of the zero states use both. They do *not* place contact slots; different pairs can still compete for the same slot in a row.

The compact panel passes every bare residue and scalar-average test. The wide panel passes the stronger test at all 55 branches: `wide.json` gives a bag of signed signatures and their integer multiplicities at each branch. At k=28 the coupled trades directly solve the actual rows and actual permutations, with zero signed correction in each row. The other 54 budget certificates are not claims of full or even individual placement at particular slots.

## 4. Frozen fourth-star obstruction: a second coordinate cannot be carried

Once branch b=28 is filled, let x in a candidate fourth branch k have existing contacts x, y=F_k(x), z=G_k⁻¹(x) at star,0,28, respectively. Each of its 53 new contacts chooses an input u in one remaining branch i. It contributes route targets u,F_i(u),G_i⁻¹(u) at the three centers. The missing triples among the three target sets are respectively
$$
(x,y,z),\qquad(y,x,z+28),\qquad(z,x,y-28).
$$
They are three distinct slots each by girth. Their sum differences yield two necessary residues
$$
\sum_i\delta_i t_i\equiv k-28,\qquad
\sum_i(g(a_i)-g(c_i))t_i\equiv28-g(k)\pmod{56}.
$$
For the second equation, at a traded input u the inverse G shifts change by ±(g(a_i)−g(c_i)) in exactly the same two columns as the F corrections. The sum of unmodified inverse shifts over all new columns is g(k) mod 56. Both equations use the same signatures, not independent ones. A complete fourth star must still meet the individual-column budgets of §3.

At k=36 the wide board has no signatures passing the two residues. At each of the other 53 indices a short integer certificate separates the admissible signatures from the branch-wide budgets. If M_i=u_i−v_i and L_i=min(u_i,56−v_i), the stored integers A_i,C_i (with C_i≥0) satisfy
$$
\sum_i A_i(56t_i-M_i)+C_i(56\mathbf1_{t_i=1}-L_i)>0
$$
on every admissible signature. Summing this strict inequality over all 56 rows would contradict the exact margins and upper bounds. The certificate was found by linear programming; the replay tests strict inequalities using only integers. Thus no completion on the frozen wide board is possible, despite its passing all one-coordinate budget tests. A natural next construction target is a different reduced transversal g or overlapping trades that can independently tune the two carry directions while preserving the exact rows. No unrestricted Moore graph or Chan–Pak conclusion follows.

Run `python3 verify.py` in this directory. No optional packages or solver are needed to replay.
