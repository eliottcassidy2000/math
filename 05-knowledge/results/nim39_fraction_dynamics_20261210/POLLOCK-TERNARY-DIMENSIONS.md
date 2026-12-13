# Five cubes on the Selfridge orbit and five tetrahedra on a ternary phase

The coefficient $78\,557$ has a period-36 covering system for the exponential sequence $78\,557\cdot2^e+1$. It also has exact additive representations. The arguments below keep the exponent on that sequence, the centered indices in a tetrahedral representation, and the dimensions of simplex numbers as three separate variables. [The actual covering primes and exponent classes](../shannon_sierpinski_cover_rigidity_78557_20261213.md) · [Pollock's tetrahedral conjecture and the four-term exceptions](https://mathworld.wolfram.com/PollocksConjecture.html)

## The optimal uniform cube budget is five

**PROVED.** Every $78\,557\cdot2^e+1$, $e\ge0$, is a sum of at most five nonnegative integer cubes. Five is necessary for this family. On the subfamily $e\equiv2\pmod3$, $e\ge11$, at most four suffice.

For the coefficient $78\,557\cdot2^e$, four cube bases at the three starting exponents are

| $e$ | Four bases |
|---:|---|
| 1 | $11,13,33,49$ |
| 5 | $5,50,52,131$ |
| 6 | $68,80,125,131$ |

Doubling all bases advances $e$ by three. Adjoin the unit cube for the target, covering these three full progressions. The remaining exponents $0,2,3$ have target cube bases $(20,20,27,35)$, $(13,42,46,52)$, and $(16,31,52,61,61)$, respectively. At $e=11$ the coefficient has three cube bases $(47,392,465)$, hence so does every descendant spaced three exponents apart. For sharpness, at $e=3$ the target is $628457$. Form the finite set $A$ of $u^3+v^3\le628457$ with $0\le u\le v\le85$. Since $86^3>628457$, testing $A\cap(628457-A)=\varnothing$ excludes every four-cube representation, including representations padded with zeros. The integer checks are in the [replay](pollock_ternary_dimensions.py). This uniform five is specific to this exponential orbit and uses the cubic Platonic sequence.

## A denominator-27 identity reaches infinitely many actual five-tetrahedron targets

**PROVED.** Every $78557\cdot2^{18+54j}+1$ with $j\ge0$ is the sum of five positive tetrahedral numbers. Put $H(s)=(s^3-s)/6$. The polynomial identity over $\mathbb Q$ is
$$
 78557m^3+1=
 H\!\left(\frac{338m-5}{27}\right)+H(13m+2)
 +H\!\left(\frac{1120m+5}{27}\right)
 +H\!\left(\frac{1155m+6}{27}\right)
 +H\!\left(\frac{1842m-6}{27}\right).
$$
The constant $1$ comes from the *moving* center $13m+2$. The other constant terms cancel in opposite pairs, with center shifts $\pm5/27$ and $\pm2/9$. For $m\equiv10\pmod{27}$ all centers are integers. Since $2^6\equiv10$ and $2^9\equiv-1\pmod{27}$, take $m=2^{6+18j}$. The first centers are $801,834,2655,2738,4366$. Reversing all shifts changes the constant to $-1$ and the integral phase to $m\equiv-10\pmod{27}$, giving five positive tetrahedra for $78557\cdot2^{45+54j}-1$ as well. No distribution conjecture on tetrahedral summands is used.

For an integer certificate write $q=27$, $A=(338,351,1120,1155,1842)$, $B=(-5,54,5,6,-6)$. In decreasing order of degree the four numerator coefficients for $6q^3\sum H((A_i m+B_i)/q)$ are
$$
 \sum A_i^3=9277424586=6q^3\cdot78557,\quad 3\sum A_i^2 B_i=0,\quad
 \sum A_i(3B_i^2-q^2)=0,\quad \sum(B_i^3-q^2B_i)=118098=6q^3 .
$$

**FINITE-EXACT minimality on the ternary denominator ladder.** Allow up to five nonnegative slots, arbitrary rational shifts of the same denominator, and any phase $m=2^k\bmod q$ occurring infinitely often. For the fixed polynomial $78557m^3+1$, none of $q=1,3,9$ works. At $q=27$ exactly one sorted slope multiset works. There are respectively $18,493,4453,39179$ candidate slope multisets before testing the shifts. For integral slopes and shifts even the scaled polynomials $78557\cdot2^r m^3+1$ have no identity for $0\le r\le12$. In particular no purely dyadic slopes of denominator at most eight work for any of the three base exponent classes, since replacing $m$ by $8m$ clears those slopes. The finite result leaves larger dyadic denominators and unrestricted tetrahedral representations open.

To reproduce the slope counts, enumerate all sorted nonnegative five-tuples with $\sum A_i^3=6q^3\cdot78557\cdot2^r$ (a zero slope allows a static summand). Pair sums leave three increasing indices to search. For each unit power-of-two phase $h\bmod q$ the moving shifts satisfy $B_i\equiv-A_i h\pmod q$ and $3\sum A_i B_i^2=q^2\sum A_i$. This positive bound makes the shift search exhaustive, including cancellations from arbitrarily signed shifts. Check the quadratic coefficient and then any constant remainder with the unused slots. Run `python3 -B pollock_ternary_dimensions.py --denominator 27 --through 0` for the largest denominator certificate or `--through 12` for the dyadic search. The fast default replay verifies the polynomial identity directly.

### The same integer passes the tetrahedral test and fails a two-simplex test

The [incoming two-summand theorem at eleven](../../../research/simplex_two_leading_digit_split_primes_and_11adic_obstruction_20261213.md) proves that, at every dimension $d=2·11^a$ with $a≥1$, two dimension-$d$ simplex numbers miss exactly the residues 96 and 107 modulo 121. These local obstructions hit an explicit part of the positive five-tetrahedral progression above. In a full period of 110, the powers of 2 run through every unit modulo 121 and $78557≡28$. Thus $78557·2^e+1$ hits 96 exactly at $e≡38$ and 107 exactly at $e≡98$ modulo 110. Substituting $e=18+54j$ gives respectively $j≡35,30$ modulo 55. Therefore **every exponent $e≡1908$ or $1638$ modulo 2970 gives a positive five-tetrahedron sum which fails even the two-summand local test in every one of the dimensions $22,242,2662,\ldots$**. Conversely the other 53 classes of $j$ miss both obstructions at precision 121. This last assertion refers only to that precision. The centered shape and dimension tests genuinely separate on the very same infinite family of integers.

## What the coefficient itself represents

**FINITE-EXACT.** Slots in a single family below are unordered positive summands, with repetitions allowed. The columns count representations at the minimum length. The replay exhausts every increasing list with repetition and target $78\,557$.

| Platonic summand | Minimum length | Number at minimum | One list of summand values |
|---|---:|---:|---|
| Tetrahedral | 4 | 7 | $1,9880,30856,37820$ |
| Octahedral | 4 | 2 | $1156,11726,16269,49406$ |
| Cubic | 5 | 2 | $125,125,125,9261,68921$ |
| Icosahedral | 5 | 4 | $1,2260,25432,25432,25432$ |
| Dodecahedral | 5 | 2 | $1,1,455,2024,76076$ |

For the different problem of taking one $S_d(n)=\binom{n+d-1}{d}$ from each *labeled* dimension $d=2,3,6,18,36$, there are 164 nonnegative index tuples, including 89 all-positive. Exactly 31 tuples have equal last two indices, and eight use only the first three ranks. One positive tied representation is
$$
 78557=39621+120+38760+19+37,\qquad (n_2,n_3,n_6,n_{18},n_{36})=(281,8,15,2,2).
$$
It uses the actual offset $19+37=56$. The first three ranks already miss $61$ despite representing this larger integer eight ways. The underlying mixed universality question remains open. [Mixed-rank local and global tests](../prime_cycle_surfaces_20261207/DIMENSIONS.md)

## A complete four-index reduction with three allowed center digits

The centered value $H(s)$ is tetrahedral at index $s-1$. The ternary operation on a centered index uses $s\mapsto3s+\epsilon$ with $\epsilon\in\{-1,0,1\}$. To ask when its digits give a scale-independent positive family, allow a common integer dilation parameter $m\ge1$ and positive slopes. Consider identities
$$
      K m^3+1=1+\sum_{i=1}^{k}H(a_i m+\epsilon_i),\qquad k\le4,
      \quad a_i\ge1,\quad\epsilon_i\in\{-1,0,1\}.
$$
The displayed one is a fixed tetrahedral unit. Zero terms at the first scale can be omitted. The same classification holds if the equation is required only at infinitely many integer scales, since both sides are polynomials.

**PROVED.** Every such $K$, and only such a $K$, belongs to one of the following families.

* $K=a(3a^2+2t^2)$, $a\ge1$, $0\le t\le2a$. The opposite nonzero digits have the same slope $a$, and zero-digit slopes are $2a-t,2a+t$ (omit a zero slope).
* $K=h^2(a+10h)$, where $a$ is the hypotenuse of an integer right triangle with legs $b,c$ and semiperimeter $h=(a+b+c)/2$. The nonzero digits at slopes $b,c$ have the same sign, the one at $a$ the opposite sign. The fourth slope is $4h$. Primitive possibilities therefore run over the actual ternary primitive Pythagorean tree, allowing exchange of the legs and a common dilation.

Indeed the quadratic and linear coefficients must vanish:
$$
 \sum_i a_i^2\epsilon_i=0,\qquad \sum_i a_i=3\sum_{\epsilon_i\ne0}a_i .
$$
There must be both signs and at least one zero digit. Two nonzero digits give the first case immediately by adding the cubes of the slopes and dividing by six. With three, equality of the signed squares gives the right triangle. Put $s=2h=a+b+c$. Then $2bc=s(s-2a)$ yields $a^3+b^3+c^3=s^2(3a-s)/2$, and adjoining $(2s)^3$ gives the second coefficient. The constant terms vanish because $H(-1)=H(0)=H(1)=0$. The primitive $(3,4,5)$ gives $2340m^3+1$ with five tetrahedral terms for every $m$. The one-unit-slope first family gives $3m^3+1,5m^3+1,11m^3+1$. [Euclidean addresses of primitive triples](BERGGREN-GAME.md)

**Sharp obstruction for the Selfridge coefficient.** No $K=78557\cdot2^e$, $e\ge0$, lies in either family. Its odd part $17\cdot4621$ is squarefree. In a primitive right triangle $h=u(u+v)$ for coprime Euclidean parameters $u>v$ of opposite parity. The odd factor $u+v>1$ forces an odd square into $K$, including after common scaling. In the first family, dividing $a,t$ by their gcd removes a cube factor; the removed gcd can only be a power of two. For an odd primitive $a$ the remaining $K$ is odd and must equal $78557$, but $3a^3\le K\le11a^3$ contains no divisor $a$ of $78557$ in the required range. For even $a$, $t$ is odd. Put $a=2^k u$ with $u$ odd. Then
$$
       t^2+3a^2/2=78557/u,qquad 0\le t\le2a.
$$
In particular $a\le\sqrt{2\cdot78557/3}<229$, so $u=1$ or $17$. The upper and lower bounds on $t$ force $a=128$ or $34$, respectively. Their required squares $53981$ and $2887$ lie strictly between consecutive squares. Thus the four-index moving ternary template fails even though the five-cube theorem holds. Its failure makes no assertion about five arbitrary tetrahedral summands at any individual target.

### What changes when the unit moves

**PROVED.** With positive integral slopes in every occupied slot, arbitrary integral shifts, and no static term, the least $K$ permitting an identity $K m^3+1=\sum_{i\le5}H(a_i m+b_i)$ is **143**. The unique minimum up to permutation is
$$
 H(m+2)+2H(m-1)+H(7m)+H(8m)=143m^3+1 .
$$
For $K\le143$ the slopes have cube sum at most $858$. The constant condition forces some $|b_i|\ge2$; both signs occur by the quadratic condition. The zero-shift slopes sum to $\sum_{b_i\ne0}(3b_i^2-1)a_i$. If any $|b_i|\ge3$ this sum is at least 26, and two shifts of magnitude at least two force at least 22. At most three zero-shift slots are available in either case; Jensen's inequality gives cube sum at least $22^3/9>858$. So there is exactly one shift of magnitude two, necessarily $+2$. One additional nonzero shift would require $2a_i^2=a_j^2$, impossible. At least three nonzero shifts now leave at most two zero-shift slopes with sum at least $11+2+2=15$. They cost at least $7^3+8^3=855$, leaving just three unit slopes. Quadratic cancellation requires the other two signs to be negative, as displayed.

**PROVED for integer slopes and shifts.** If $3\nmid K$, a positive five-slot polynomial identity $K m^D+C=\sum H(a_i m^{k_i}+b_i)$ cannot mix different positive scales $k_i$, even if static terms are allowed. At the top scale $k$ the leading coefficient gives $D=3k$ and the sum of the top slope cubes is $6K\equiv\pm3\pmod9$, requiring at least three slots. If there is a smaller scale, its lowest positive degree $l$ must have at least two slots to cancel the linear coefficient $\sum a_i(3b_i^2-1)$. This uses all five. Of these two shifts exactly one is zero and the other nonzero. Their quadratic coefficient cannot vanish, so the top scale must be $2l$ to cancel it. Then the bottom cubes produce a positive term at $3l$, whereas the top terms have degrees $2l,4l,6l$. This contradiction gives the claim. The same conclusion holds for dyadic slopes and integral shifts by clearing denominators on the input. The successful denominator-27 family above uses a single scale with genuinely fractional shifts.

**PROVED for rational shifts.** In a five-slot mixed-scale identity with positive rational slopes, the top scale must have at most two slots, so $6K$ must be a sum of at most two positive rational cubes. In particular the single-scale conclusion extends to arbitrary rational shifts when the slopes are integral at three and $3\nmid K$. If there were three top slots, the preceding degree argument would leave two bottom slots, and their linear and quadratic coefficients would *both* have to vanish. With slope ratio $r>0$ and first shift $b$, the second shift is $-r^2b$, and the linear condition becomes $3r(r^2-r+1)b^2=1$. Thus $X=3r$, $Y=3/b$ give a rational point with $X>0$ on
$$
 E:\ Y^2=X(X^2-3X+9),\qquad \text{or, at }X=x+1,\quad Y^2=x^3+6x+7 .
$$
In fact $E(\mathbb Q)=\{O,(0,0)\}$ in the first model. In the standard two-isogeny descent the positive squareclasses of $X$ divide $9$, leaving $1,3$. Class three would require $N^2=3(U^4-U^2V^2+V^4)$ for coprime integers $U,V$; the bracket is always one modulo three. The first image therefore has size one. The dual curve $Y^2=X(X-3)(X+9)$ has all four possible squareclasses $1,-3,3,-1$ already on its two-torsion and at infinity. The descent identity $2^{\mathrm{rank}+2}=1\cdot4$ gives rank zero. Good reductions at 5 and 7 have 4 and 8 points, so the torsion order divides four. There is only one nonidentity rational two-torsion point, and doubling to it would require $X^2=9$ by the duplication formula; neither $X=3$ nor $X=-3$ has a rational ordinate. This excludes the required two-slot cancellation. [Two-isogeny descent formula, Cohen §8.2](https://swc-math.github.io/aws/2006/06CohenExtract.pdf#page=139)

## Tripling the index and dimension gains exactly three trits per step

**PROVED.** For all integers $n,d\ge1$, put $A_j=S_{3^jd}(3^jn)$. With $v_3$ the ternary valuation, the exact first changing digit is
$$
 v_3(A_{j+1}-A_j)=2+v_3\bigl(S_d(n)d\,n(n+d)\bigr)+3j .
$$
Thus the correlated $2\to6\to18$ ranks at indices $n,3n,9n$ agree to successively greater precision. Rank $36$ lies on the separate ray $4\to12\to36$. This is a simplex specialization of the Jacobsthal–Kazandzidis phenomenon; the following argument retains the first nonzero digit for sums with several slots. [Robert and Zuber on the supercongruence](https://libra.unine.ch/server/api/core/bitstreams/a0a986dc-f2ef-4aac-8684-aad33202d845/content)

After canceling the multiples of three in the factorial product, pair $i$ with $3d-i$ to get
$$
 R=\frac{S_{3d}(3n)}{S_d(n)}
   =\prod_{\{i,3d-i\},\ 0<i<3d,\ 3\nmid i}
     (1+9z c_i),\qquad z=n(n+d),\quad c_i=\frac1{i(3d-i)} .
$$
Write $a=v_3(d)$. For each $k\ge1$, reduction modulo $3^{a+1}$ gives $\sum_i c_i^k\equiv(-1)^k d\bmod3^{a+1}$. Indeed the sum over all unpaired indices consists of $d/3^a$ complete unit residue systems, with $[i(3d-i)]^{-k}\equiv(-1)^k i^{-2k}$. The unit sum of $i^{-2k}$ is $2\cdot3^a$ modulo $3^{a+1}$: the assertion starts at $3$, and summing over the three successive lifts multiplies the preceding sum by three at one more digit, because the linear lift corrections cancel. Halve the unpaired sum. In the convergent ternary logarithm of $R$, the first term $9z\sum c_i$ has order $v=2+v_3(z)+a$. Every higher term has order $k(2+v_3(z))+a-v_3(k)>v$. Consequently $R-1\equiv-9dz\bmod3^{v+1}$ and $R$ is a unit congruent to one modulo nine. Scaling $n,d$ by $3^j$ and keeping this leading unit digit proves the formula.

For a finite list of positive slots set $W_i=S_{d_i}(n_i)d_i n_i(n_i+d_i)$ and $b=\min_i v_3(W_i)$. A zero-index slot can be omitted. For $F_j=\sum_i S_{3^j d_i}(3^j n_i)$ the same calculation gives
$$
 \frac{F_{j+1}-F_j}{3^{2+b+3j}}\equiv-\sum_i\frac{W_i}{3^b}\pmod3 .
$$
Whenever the indicated digit survives, the valuation is exact **at every depth**. For the positive tied $78557$ representation above the five $W_i$ have valuations $(1,2,4,2,2)$. Thus $v_3(F_{j+1}-F_j)=3+3j$. The number $78557$ is represented by the original fixed ranks; the lifted $F_j$ use new dimensions and are distinct integer heights. This correlated dilation differs from drawing independent indices in the [ternary representation laws](SIMPLEX-ODD.md).

**Replay.** Run `python3 -B pollock_ternary_dimensions.py` from this directory for the finite enumerations, the cube-cover certificates, and the tested precision laws. [Verifier](pollock_ternary_dimensions.py)
