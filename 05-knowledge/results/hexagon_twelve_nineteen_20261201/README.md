# Twelve rim positions, twelve constraints, and the 19-cell hexagon

**PROVED and FINITE-EXACT**, December 1, 2026. The common integers arise from several different mechanisms. The central bridge below is an exact constraint calculation, not a proposed numerical explanation of Waring's theorem or of the tournament census.

## 1. The rim and the rank really are the same twelve

Use the triangular lattice in axial coordinates, with distance $\|(x,y)\|=\max(|x|,|y|,|x+y|)$. The radius-$r$ ball, $r\ge1$, has $N=3r(r+1)+1$ cells, $6r$ on its rim, and $3(2r+1)$ lines in the three families $x,y,x+y$.

**The complete line-sum map has rank exactly $6r$ over every field.** A dependence is three functions $f,g,h$ of the line levels, with $f(x)+g(y)+h(x+y)=0$ throughout the ball. Setting either variable to zero reduces this to
$$
h(x+y)-h(0)=[h(x)-h(0)]+[h(y)-h(0)]
$$
whenever all three levels fit. Taking $y=1$ connects all levels $-r$ through $r$. Thus $h$ is affine on the integer levels and $f,g$ have the opposite slope. There are exactly three parameters: two constants and one slope. In particular at radius 2 there are **19 cells, 15 line equations, and 12 independent equations**, even in characteristic 2 or 3. The coincidence of rank and rim size holds at every radius.

But the rim is not a coordinate basis. **The kernel supported only on the rim has dimension $1+2\lfloor(r-1)/2\rfloor$ over every field.** Number the six corners cyclically by $j$, and write $p_{j,t}$ for step $t$ along the side $j\to j+1$ for $0<t<r$. A non-extreme line joins two rim locations; it pairs opposite corners at level zero, and joins $p_{j,t}$ to $p_{j\pm2,r-t}$ at other levels. A homogeneous rim assignment gives opposite values at each such pair. For $t<r/2$, in each side parity the paired levels $t,r-t$ form a six-cycle, giving one alternating variable; their contributions cancel on every extreme side. If $r$ is even, the midpoint levels form two triangles, so each parity value satisfies $2u=0$. In odd characteristic they vanish. In characteristic two let the two values be $u_0,u_1$; the side equations advance the corner value by $u_{j\bmod2}$. Comparing three advances with the opposite-corner equation forces both $u_i=0$. The only remaining corner freedom is the alternating assignment on six corners.

For radius 2, **one marked corner is enough after all interior values and line sums are known**. It is also necessary in general. Over the rationals, if all sums are $M$, the interior six-site sum $I$ and center $c$ must satisfy $I+2c=M$. To see it, sum the six extreme lines, the three central lines, and the six offset-one lines. For total corner and midpoint values $C,O$ these give $2C+O=6M$, $C+I+3c=3M$, and $O+I=3M$. Thus only six of the seven interior coordinates are free; a corner is the seventh. This is a concrete version of the repo's [marked-inverse and hidden-coordinate principle](../moore_125_affine_panels_and_nemenyi_inverse_20261127/README.md).

## 2. Why 19 is the only nontrivial normal size, and where another twelve appears

For normal labels $1,\ldots,N$ every direction has $x=2r+1$ lines, so $x\mid N(N+1)/2$. Since $32N(N+1)/2=(3x^2+1)(3x^2+5)$ and $x$ is odd, this forces $x\mid5$. Thus only $r=0$ or 2 can occur. At radius 2, $M=190/5=38=2\cdot19$. A normal solution, in axial rows from top to bottom, is:
~~~
    18 11  9
   17  1  6 14
  3  7  5  8 15
   19  2  4 13
    16 12 10
~~~
The exact replay proves uniqueness up to rotation and reflection. It enumerates the 56,160 ordered inner-ring assignments compatible with a center and $I+2c=38$ (the six distinct positive values force $c\le8$). The two midpoint triangles fix the six outer midpoints by their pair sums. Try each unused value for the first corner, propagate the other corners along the extreme lines, and check all labels and all lines. The resultant **12 oriented boards** are one free dihedral orbit: symmetry fixing a full board of distinct labels must fix every cell. All solutions have center 5 and inner-ring set $\{1,2,4,6,7,8\}$.

The centered hexagonal and triangular formulas are $1+3r(r+1)$ and $1+3s(s+1)/2$. Their equality is $(2s+1)^2-2(2r+1)^2=-1$. Thus the coincidence at 19 ($r=2,s=3$) belongs to an infinite Pell sequence starting $1,19,631,21421,\ldots$; the magic integrality test chooses only 19 among the nontrivial overlaps. Also 19 is the eighth prime, following $2,3,5,7,11,13,17$.

## 3. A literal four-power tournament on the 19 cells

The map $f(x,y)=x+8y\bmod19$ is a bijection on the radius-two ball. The rotation $(x,y)\mapsto(-y,x+y)$ multiplies $f$ by 8, since $8^2-8+1=0\bmod19$. The three nonzero six-cell orbits are the inner ring, rim corners, and rim midpoints. This map labels **positions**, not the magic permutation of the labels.

The phenomenon extends to every radius: $\mathbb Z^2$ with matrix rotation above is the Eisenstein lattice (in its 60-degree basis). Let $a=(r+1,r)$. The lattice spanned by $a$ and its rotate has covolume $N$ and is an Eisenstein ideal of norm $N$. A nonzero vector in it has Euclidean squared norm either $N$ (the six rotates of $a$) or at least $3N$, since the Eisenstein norm never equals 2. A point of graph norm at most $2r$ has squared Euclidean norm at most $4r^2$, by convexity on the six-corner ball. As $3N>4r^2$ and the six rotates of $a$ have graph norm $2r+1$, no two radius-$r$ cells can differ by a nonzero vector of the ideal. Hence this ball gives a full set of residue representatives. Concretely $rx-(r+1)y\bmod N$ is the quotient map; its kernel contains the ideal (it vanishes on both generators), and it is onto because $r,r+1$ are coprime. At $r=2$ dividing by 2 gives the displayed modulus-19 map.

Now orient $v\to w$ if $f(w)-f(v)$ is a nonzero fourth power mod 19. Fourth powers are precisely the nonzero squares there, and $-1$ is a nonsquare, so this is an actual tournament (Paley 19). The multiplier 8 has order six and is a nonsquare. Therefore **60-degree rotation takes the tournament to its converse**, and 120-degree rotation preserves it. More generally, alternating the choice on each of the three six-cell orbits gives exactly $2^3=8$ translation-invariant arrow rules with this rotation–converse action. This is a finite-field connection to fourth powers, not a claim that the eight rules are pairwise nonisomorphic or that they represent the eight size-five self-converse classes.

## 4. Put the sharp Waring witness on the hexagon

The [Balasubramanian–Deshouillers–Dress theorem](https://www.mathunion.org/fileadmin/ICM/Proceedings/ICM2010.1/ICM2010.1.pdf#page=193) gives $g(4)=19$. The lower witness is 79: below $3^4=81$ the only positive fourth powers are 1 and 16, and the shortest expression is four 16s and fifteen 1s. In contrast, mod 19 any residue is a sum of two fourth powers allowing zero (the ten-element allowed set intersects each translate of its negative). The residue of 79 is 3, a nonsquare, so it takes two, not one. That is an explicit loss of the integer obstruction under the finite-field projection.

On the 19-cell hexagon put the four 16s and fifteen 1s on the cells. This gives a real **placement problem for the Waring witness**. Each direction has mean line sum $79/5$. The exact minimax discrepancy from that mean is $59/5$; the minimum sum of squared discrepancies over 15 lines is $12510/25$. Both are attained by exactly the same six placements. One puts the 16s at $(-2,0),(-1,2),(1,1),(2,-2)$; all other cells are 1.

For the lower bound, two 16s sharing a line give a line total at least 33, already worse in the max norm. If no line collides there is one empty line (no 16) per direction. At most one empty line can be central. Otherwise, after rotating/reflecting, both $x$ and $y$ marks are permutations of $\{-2,-1,1,2\}$ with distinct sums in the allowed range. If $x=2$ pairs with $y=-2$, then $x=-2$ must pair with $y=1$ to avoid another sum zero, leaving $x=1,y=-1$ as the only legal choice for $x=1$, another zero. Symmetry rules out $x=-2,y=2$. The remaining choices for $x=\pm2$ give sums $\pm1$, and either remaining feasible pairing of $x=\pm1$ would repeat them. Thus a noncentral empty line forces discrepancy at least $79/5-4$.

For the squared bound use deviations scaled by five. The per-direction relaxed minimum is 3,670, with no collision and a central empty line. Changing that empty line's length from 5 to 4 adds 750, and a change to 3 adds 1,500. A collision is worse: moving one 16-mark from a line of sum $\ge33$ to an empty line of sum $\le5$ lowers the sum of squared scaled deviations by at least $2\cdot75(5(33-5)-75)=9750$. Thus a collision cannot be optimal, and at least two noncentral empty lines force $3\cdot3670+2\cdot750=12510$. The coordinates above attain both bounds. The exact count six is checked over all $\binom{19}{4}=3876$ placements.

## 5. A typed dozen atlas from the repository

| Twelve in the repo | What survives the comparison |
|---|---|
| **Size-five tournaments:** [merged metagraph and torsion flags](../torsion_thresholds_square_sum_20261129/README.md) | 12 unlabelled classes, eight self-converse and two converse pairs. The 12 magic boards instead form a free orbit. No equivariant bijection can send converse to a geometric reflection: the fixed-point numbers are 8 and 0. |
| **Twelve pentagons of Petersen:** [nested Moore shell replay](../nested_moore_shells_edge_grid_20261126/README.md) | Another transitive collection of 12, but it is the quotient of the 120-element $S_5$ action by a ten-element pentagon stabilizer. The magic 12 act freely under their own dihedral group. |
| **Twelve retained Leech coordinates:** [six-pin design calculation](../leech_six_pin_restoration_and_design_strength_20261201/README.md) | The three surviving octads partition the coordinates by the two octads through them, into three four-site groups. On the 12 magic presentations, fixing a reflection and taking cosets of the four-element group generated by it and the half turn also gives three four-site groups. Taking unions of two gives the same three 8-block incidence pattern, not a claim that the hexagon is embedded in the Leech lattice. |
| **Weight 12 of $\Delta=\eta^{24}$:** [modular and supersingular atlas](../supersingular_meta_s116n.out) | A transformation weight, not a vertex or rank count. The modular exponent 24 and the Leech 24 are separate storage rules. |
| **Mod 12 in Collatz:** [coincidence and carry atlas](../collatz_coincidence_atlas_20260927.md) | $12=4\cdot3$ keeps two-adic branch data and a ternary residue; it is a coordinate chart, not the dihedral action. The [previous 3-by-5 insertion chart](../hamilton_insertion_berggren_three_five_20261201/README.md) likewise distinguishes residue addresses from the operation they encode. |

Run **node replay.js** for the normal hexagon census, genus-free Eisenstein residue tests, rim/line ranks in five characteristics, the size-five tournament census, and the fourth-power placement optimum.
