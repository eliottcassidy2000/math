# Seven tetrahedra on the entire Selfridge orbit and five on explicit phases

Let $H(s)=(s^3-s)/6$, the tetrahedral number at index $s-1$, and $N_e=78557\cdot2^e+1$. Every term is a sum of at most **seven nonnegative tetrahedral numbers**, by the three-square construction below. A denominator-27 identity gave five positive tetrahedra for $e\equiv18\pmod{54}$. The following eight progressions include that class and supply positive five-term representations in **all three** residues of $e$ modulo three. The union has exact natural density $967961132939/32233833719640$, about $3.003\%$. The all-exponent five-tetrahedron assertion remains open. The established five-**cube** bound for this orbit uses a different identity. [Original coefficient and all-exponent cube proof](POLLOCK-TERNARY-DIMENSIONS.md)

| First exponent $e$ | Period added to $e$ | Construction below |
|---:|---:|---|
| 18 | 54 | Original two pairs |
| 237 | 1458 | Forward rotation above 3 |
| 6102 | 13122 | Inverse rotation above 3 |
| 93 | 108 | Rotation of denominator 45 |
| 103 | 122868 | Pair sums $(18,100)$ |
| 50 | 720 | Pair sums $(121,315)$ |
| 80 | 11130 | Second integral point for $(121,315)$ |
| 90 | 157140 | Pair sums $(27,222)$ |

These progressions intersect exactly 17 of the original 54 residue classes:
$$
 0,2,8,13,14,18,20,21,26,31,32,36,38,39,44,49,50.
$$
One entire original class ($18$) has a proof for all its members. Of the other 53, sixteen contain newly certified infinite subprogressions; the remaining 37 receive no exponents from this table. The density follows by rational inclusion-exclusion with the elementary compatibility test $a\equiv b\pmod{\gcd(h,k)}$ on progressions $(a,h),(b,k)$. A bound of seven for sufficiently large tetrahedral sums, or an exceptional-set statement, does not imply the five-term result on the remaining sparse sequence. [Pollock's conjecture and existing status](https://mathworld.wolfram.com/PollocksConjecture.html)

## A seven-term bound for every exponent

**PROVED using the three-square theorem.** All $N_e$, for every $e\ge0$, are sums of at most seven nonnegative tetrahedral numbers. The proof also gives six summands for the coefficient $N_e-1$ at all exponents $e\ge27$. Use three symmetric pairs plus the unit $H(2)=1$. Write $e=3k+r$, $m=2^k$ and $K_r=78557\cdot2^r$. The identity
$$ H(L+x)+H(L-x)= (L^3-L)/3+L x^2 $$
reduces the choice of deviations to a ternary quadratic form. The means and target form are as follows.

| $r$ | Means of the three pairs | Equation for the deviations | Sufficient range |
|---|---|---|---|
| 0 | $dm,dm,dm$, $d=4621/128$ | $x^2+y^2+z^2=(2176-d^2)m^2+1$ | $k\ge9$ |
| 1 | $34m,34m,68m$ | $x^2+y^2+2z^2=(2303m^2+4)/3$ | $k\ge2$ |
| 2 | $64m,64m,64m$ | $x^2+y^2+z^2=(13021/16)m^2+1$ | $k\ge4$ |

For equal means $dm$ the right side is $(K_r/d-d^2)m^2+1$. The division on the first row uses the actual factorization $78557=17\cdot4621$. In the stated ranges both equal-mean targets are positive integers congruent to one modulo eight. Furthermore $0<K_r/d-d^2<d^2$, and the margin $(2d^2-K_r/d)m^2$ exceeds one already at the displayed starting scale. Thus each square-root coordinate is strictly smaller than its mean and both tetrahedral indices in each pair are admissible.

For the middle row call the target $R$. It is integral since $m^2\equiv1\pmod3$, and $v_2(R)=2$ for $k\ge2$. The integer $2R$ has odd $2$-adic valuation, and is consequently a sum of three squares by Legendre's theorem. At least one of the three coordinates is even and the other two have the same parity. Writing the coordinates as $(x+y,x-y,2z)$ gives $R=x^2+y^2+2z^2$. Also $R<(34m)^2$, so every pair has positive centers. Substituting the deviations into the pair identity now gives $K_r m^3$, to which the unit is added. [Legendre's three-square theorem, Theorem 5.1](https://math.dartmouth.edu/~stevefan/papers/On%20Geometric%20Proofs%20of%20Theorems%20on%20Sums%20of%20Squares.pdf#page=6)

The finite prefix needs no unproved coverage assumption. The verifier constructs at most five tetrahedral summands for every $0\le e\le26$, including witnesses for every residue class in that range. The proof of the infinite tail uses the three-square theorem; a five-term representation for arbitrary $e$ would require a further saving of two terms or a different construction.

## Extracting an integral binary norm from five tetrahedra

**PROVED.** Take pair means $um/2,vm/2$ and a fifth center $cm+2$, with positive integer $u,v$ and $c\ge0$. The first four centers are $um/2\pm X$ and $vm/2\pm Y$. Put
$$
 p=u+v-11c,\quad q=24K-u^3-v^3-4c^3,\qquad
 F(m)=\frac{q}{12}m^2-2c^2m+\frac p3 .
$$
Their tetrahedral sum is $Km^3+1$ if and only if
$$
                       uX^2+vY^2=F(m).
$$
This follows from $H(a+b)+H(a-b)=2H(a)+a b^2$. For even $m$ and integral $X,Y$, positive centers require the two deviations to be smaller in magnitude than their means. For affinely varying deviations $V(m)=(X(m),Y(m))$, there is an exact lift from a single point. Write $A=q/12$. The determinant condition is
$$
             J^2=uv(pq-36c^4),\qquad J\in\mathbb Z .
$$
It is necessary: the discriminant of $uX(m)^2+vY(m)^2$ is minus $4uv$ times the square of the determinant of its slope and intercept vectors. Conversely assume this square condition and take any rational vector $V_0=(x,y)$ of norm $F(m_0)=L>0$. Then
$$
 V(m)=V_0+(m-m_0)\left(\frac{Am_0-c^2}{L}V_0
            \ \pm\ \frac{J}{6uvL}(-vy,ux)\right)
$$
has norm $F(m)$ identically. The two vectors in brackets are orthogonal and the second direction has norm $uvL$. Comparing the norm and the first derivative at $m_0$, and the leading coefficient, proves the formula. For an integral $V_0$ this immediately gives another integral point at every $m\equiv m_0$ modulo the common denominator of the two slopes. If $m_0$ is a power of two, the odd part of that denominator supplies an exponent period whenever its two-part divides $m_0$.

Here are affine deviations for the last four lines of the table. Set $K=78557\cdot2^r$, $m=2^k$ and $e=r+3k$. Each pair of formulas has norm $F(m)$ identically. The verifier checks coefficients over the rationals, strict positivity at the first admitted $m$ and the slopes at infinity.

| $r$ | $(u,v,c)$ | $X(m)$ | $Y(m)$ | $k$ |
|---:|---|---|---|---|
| 1 | $(18,100,10)$ | $(475817m+23194)/61443$ | $(4900439m-3266)/102405$ | $34+40956j$ |
| 5 | $(121,315,8)$ | $(15998m+1038)/1067$ | $(24583m-20)/291$ | $15+240j$ |
| 5 | $(121,315,8)$ | $(3907163m+57438)/65318$ | $(1362319m-4754)/17814$ | $25+3710j$ |
| 3 | $(27,222,17)$ | $(409920385m-29386316)/33588594$ | $(218389432m-461)/5598099$ | $29+52380j$ |

In the second line, for example, $m_0=32768$ and $V_0=(491306,2768164)$. The slopes' common denominator is $3201=3\cdot11\cdot97$. The order of two on this denominator is 240. The output therefore handles the infinite subsequence $e=50+720j$, including terms whose exponents differ from 50 modulo 54.

## The absolute affine denominator minimum for the fixed polynomial

**FINITE-EXACT.** Fix $K=78557$. Permit at most five affine centers $(A_i m+B_i)/D$ with a common positive integer denominator $D$. Require their tetrahedral values to sum to $Km^3+1$ on infinitely many $m=2^k$, and require every center to give a nonnegative tetrahedral summand on that same set. Repetitions, omitted slots and static nonnegative tetrahedral constants are allowed. The **least** possible $D$ is $27$ among all positive integers. This threshold concerns this affine polynomial parametrization. It places no lower bound on the number of tetrahedra needed for a single numerical target or for another parametrization.

Here is the exact reduction needed for even $D$. Write $D=2^s h$ with $h$ odd. An infinite set of admissible powers of two eventually has $2^s\mid m$. Consequently the integrality of every center forces $2^s\mid B_i$, even when $A_i=0$. Write $m=2^s z$ and $B_i=2^s b_i$. The centers become $(A_i z+b_i)/h$ and the new target is $K2^{3s}z^3+1$. Among the infinitely many allowed $z$, some single residue $t\in\langle2\rangle\bmod h$ occurs infinitely often, with the unique residue zero when $h=1$. Thus all the conditions $b_i\equiv-A_i t\pmod h$ must hold in the *same* phase. Equality on infinitely many inputs makes the cubic identity polynomial. Conversely a solution of this reduced test gives the original identities with $m=2^s z$ in the selected dyadic phase. Positive slopes make the moving centers positive for all sufficiently large such powers. A negative slope cannot do so. A zero slope must give a fixed, integral, nonnegative tetrahedral value; it is tested as a static slot, and zero may pad the list.

Sort five nonnegative slopes including padding. Matching the leading coefficient gives $\sum A_i^3=6K D^3$. The linear coefficient then gives $3\sum A_i b_i^2=h^2\sum A_i$, a finite bound on every moving shift. For each common phase the search enforces $\sum A_i^2 b_i=0$ and matches the constant $6h^3$ against $\sum(b_i^3-h^2b_i)$, allowing the unused static slots to represent any remaining nonnegative integer constant. This includes moving shifts of either sign and all cancellations. Slopes and shifts need not be primitive, so every template whose coefficients have denominators dividing $D$ is included. The candidate counts below count sorted slope multisets before shift testing, and the acceptance count counts each viable multiset once.

| $D$ | Candidate counts in increasing order of $D$ | Accepted |
|---|---|---|
| 1–9 | 18, 71, 493, 306, 396, 2314, 986, 1216, 4453 | All zero |
| 10–18 | 1912, 1707, 9381, 1919, 4889, 11695, 4984, 4207, 21858 | All zero |
| 19–27 | 5940, 7898, 30596, 8648, 7535, 37885, 9495, 9325, 39179 | Zero through 26, one at 27 |

At $D=27$ the accepted slopes are $(338,351,1120,1155,1842)$. The phase $m\equiv10\pmod{27}$ works with shifts $(-5,54,5,6,-6)$. The fast default replay checks the other theorems in this note. For this complete denominator census run `python3 -B denominator_phase_lifts.py --denominator-census` in this directory. To reproduce one row only, use `--denominator D`. Both options call the original integer slope and offset routines on the reduced problem and compare against the counts above. [Polynomial identity and offset verifier](pollock_ternary_dimensions.py)

## Why this pairing selects the denominator-27 seed

**FINITE-EXACT with local exclusions.** At $K=78557$ require integer pair sums $um,vm$ and an integral fifth slope $c$ in $cm+2$, allowing arbitrary rational affine deviations. Necessarily $p,q\ge0$. The square condition leaves exactly five triples $(u,v,c)$ with $u\le v$:
$$
 (5,67,6),\ (12,90,6),\ (52,120,11),\ (54,111,13),\ (78,96,6).
$$
Exhaustion is finite since $u^3+v^3+4c^3\le24K$ and $11c\le u+v$. A zero $p$ or $q$ forces $c=0$; $p=0$ is then impossible and $q=0$ would express $24K\equiv3\pmod9$ as two cubes. Only **one** of the five triples permits integral deviations on an even dyadic scale.

* The first triple requires $5X^2+67Y^2=131968m^2-72m+2$, impossible modulo eight. In the second, the right side is $96148m^2-72m+12$, a unit modulo three on a power of two, while the entire left side is divisible by three.
* The intercept norm in the third triple is $52X(0)^2+120Y(0)^2=17$. The valuations of the two terms have opposite parity, so a unit result requires integral inputs; modulo three the right side is a nonsquare. In the last triple the intercept equation after division by three is $26X(0)^2+32Y(0)^2=12$. The left side has even ternary valuation since its two unit coefficients agree modulo three and two nonzero squares cannot sum to zero there.
* The survivor has $u:v=54:111=18:37$. The original diagonal shifts $5/27$ and $2/9$ give an explicit solution. At $K=4\cdot78557$ the same enumeration leaves only $(57,121,14),(60,100,14)$. Their intercept norms are respectively eight and two. In both, the first coefficient has ternary valuation one and the second is one modulo three, excluding rational solutions by the same unit argument. Advancing to $K=32\cdot78557$ is what permits the $(121,315,8)$ construction for that exponent residue. [Independent exhaustive affine search at small denominators](POLLOCK-TERNARY-DIMENSIONS.md)

## Splitting the original five terms into rotations

For the surviving $(54,111,13)$ put $m=2t$, $x=3X$, $y=Y$. The starting deviations are
$$
       x=(782t+5)/9,\qquad y=(2-229t)/9 .
$$
They have invariant norm
$$
       2x^2+37y^2=(351485t^2-2028t+22)/9.
$$
Our integrality condition is $x\in3\mathbb Z$, $y\in\mathbb Z$. Every rotation preserves the positive-center bounds for $t\ge1$: the norm is at most $351485t^2/9$, which bounds $|x|/3<54t$ and $|y|<111t$. For $a^2+74b^2=1$ the matrix $R(a,b)=\bigl(\begin{smallmatrix}a&-37b\\2b&a\end{smallmatrix}\bigr)$ preserves this norm. Direct substitution gives the following complete integrality progressions in $t$ for the displayed matrices.

| $(a,b)$ | $t$ required | $t=2^{k}$ required | $e=3(k+1)$ |
|---|---|---|---|
| $(1,0)$ | $5\pmod{27}$ | $5\pmod{18}$ | $18\pmod{54}$ |
| $(95,26)/243$ | $577\pmod{729}$ | $78\pmod{486}$ | $237\pmod{1458}$ |
| $(95,-26)/243$ | $4361\pmod{6561}$ | $2033\pmod{4374}$ | $6102\pmod{13122}$ |
| $(-29,4)/45$ | $19\pmod{135}$ | $30\pmod{36}$ | $93\pmod{108}$ |

**PROVED.** The first three rows exhaust the union of phases of *every* rational rotation with denominators a power of three. Higher powers of a generator give nested subprogressions. To see this use the imaginary quadratic integer ring $\mathbb Z[\sqrt{-74}]$ and $z=2x+y\sqrt{-74}$. Rotation is multiplication by $a+b\sqrt{-74}$. The prime three splits into two conjugate ideals. A prime above three has ideal class of exact order five: $13+\sqrt{-74}$ has norm $3^5$, is supported at only one of those primes, and no primitive element $A+B\sqrt{-74}$ has norm $3^j$ for $1\le j<5$. Indeed $B\ne0$ already costs 74, and $81-74=7$ is not a square. Therefore a norm-one element integral away from three has opposite valuations $h,-h$ with $5\mid 2h$, whence $5\mid h$. Dividing by the appropriate power of
$$
 \rho=\frac{13+\sqrt{-74}}{13-\sqrt{-74}}=\frac{95+26\sqrt{-74}}{243}
$$
leaves an ordinary unit, necessarily $\pm1$. This proves the generation statement, including both signs. A reflection only introduces conjugation or signs, which preserve integrality and give the same union.

Choose the ternary square root $\delta$ of $-74$ congruent to $13\pmod{243}$ and set
$$
 f_\pm(t)=1564t+10\ \pm (2-229t)\delta .
$$
The two coordinates of $z$ in the split local field are $f_\pm(t)/9$. Under $\rho^h$, for $h>0$ their valuations change by $-5h,+5h$. After the positive change the latter already has valuation at least three. Both outputs must be integral with their sum zero modulo three, exactly the condition for $x\in3\mathbb Z_3$, $y\in\mathbb Z_3$. It follows that $v_3(f_+(t))\ge 3+5h$ is necessary and sufficient. The coefficient of $t$ in $f_+$ has valuation two, so this is one class modulo $3^{1+5h}$ nested inside the $h=1$ class. For negative powers apply the same argument to $f_-$; its coefficient is a unit, giving a class modulo $3^{3+5|h|}$ nested inside the inverse row. The matrices have denominators supported only at three, so local integrality here is global. These three progressions alone have density $253/13122$.

There is also a limit for *all* integral vectors in the original norm equation, even ones obtained without a rotation formula. Locally at three, $18X^2+37Y^2$ represents exactly $(1+3\mathbb Z_3)\cup9\mathbb Z_3$. When $Y$ is a unit, Hensel lifting with $X=0$ gives the full first coset. When $Y=3y$ the remaining form $2X^2+37y^2$ is split because $-74$ is a square, and its two linear factors have unit determinant. Taking $t=2^k$ modulo 81 shows that a necessary and locally sufficient condition on the original exponents is
$$
             e\bmod162\ \in\ \{18,39,72,75,93,108,126,147\}.
$$
Even this local filter is generous. At $e=39$ it passes, yet the positive binary norm equation has no integral solution, by exhausting $0\le X\le\lfloor\sqrt{655214606566/18}\rfloor$. This failure concerns the prescribed pair means. Other five-tetrahedron representations remain possible.

**Replay.** Run `python3 -B denominator_phase_lifts.py` in this directory. It checks the polynomial coefficients over the rationals, all eight phase periods and their exact union, the bounded pair-sum search, the ternary obstruction, and the integer norm counterexample. [Verifier](denominator_phase_lifts.py)
