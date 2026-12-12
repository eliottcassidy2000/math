# The cubic coordinate that reads a Collatz section

Write $C(a,b)=4a^3+27b$. Fix the accelerated Collatz convention $a'=(3^e a+e)/2$, $e=a\bmod2$. The following lift is defined over the rationals and their dyadic completion. For a single affine step $a'=ua+v$ there is exactly one choice of $b'$ with $C(a',b')=u^3 C(a,b)$:
$$
 b'=u^3 b-\tfrac4{27}\big((ua+v)^3-(ua)^3\big).
$$
Thus the even step gives $b'=b/8$ and the odd step gives $b'=27b/8-(27a^2+9a+1)/54$. Pure rescaling already fails on the odd input $a=1,b=0$. These lifts compose because the differences of cubes telescope. When $a_0,b_0$ are 3-integral, after the first odd step and thereafter $v_3(b_n)=-3$. Indeed $C_n=(3^m/2^n)^3 C_0$ for $m$ odd steps. The current $a_n$ stays a 3-adic unit after the last odd step, and $27b_n=C_n-4a_n^3$. Arbitrarily many later odd steps do not accumulate further powers of three in this denominator.

On the dyadic side, if $a_0,b_0\in\mathbb Z_2$, then $b_0,\ldots,b_n$ are all dyadic integers exactly when $8^n\mid C_0$ in $\mathbb Z_2$. Consequently the unique integral lift for the entire infinite itinerary sits on $b=-4a^3/27$. For a transverse lift, $v_3(C_n/C_0)=3m$ and $v_2(C_n/C_0)=-3n$. The two valuations record elapsed time and the number of odd steps; they discard the order of those steps. The connected moment-curve problem on main uses a square-character discriminant to count possible splittings. Here the endpoint supplies the independent missing coordinate. [Incoming cubic fiber calculation](../fermat_erdos1192_opposite_cubic_translate_discriminant_obstruction_20261212.md) · [Critical value, literal linear parameter and elliptic model](CUBIC-CLOCKS.md)

## A lossless pair of coordinates for continuing the Nim test

**PROVED.** Fix an odd integer $s>0$ and integer $z$. For the code $F(x)=Q((x-z)/s)$ on a low raw prefix $p<2^r$, take $a_0=(p-z)/s$ and choose $C_0=s^{-3}$. Let $w=F_r(p)$, $m=\operatorname{wt}(w)$, and $a_r=T^r(a_0)$. The remaining map on the upper raw address is exactly
$$
 F(p+2^r X)=w+2^r Q(\lambda X+a_r),\qquad
                8^r C_r=\lambda^3,\qquad\lambda=3^m/s .
$$
This follows by composing the branches on their actual prefixes. The pair $(8^r C_r,a_r)$ identifies the remaining map exactly: a rational cube determines its root, and dyadic parity coding is injective. Conversely equality of two such maps implies equal coefficients by evaluating their decoded arguments at zero and one. The classical parity conjugacy supplies this last property. [Bernstein and Lagarias](https://websites.umich.edu/~lagarias/doc/bernstein.pdf)

At $s=3^j$, reaching cubic valuation zero means that the prefix has seen exactly $j$ odd steps. An upper section equal to $Q(X+1)$ also requires $a_r=1$. Removing that endpoint condition would confuse different future Nim tests. The actual rational maps even satisfy $F_3(2x+1)=1+2F_2(x)$: the denominator-nine code is the odd child of its denominator-27 rival. Their even children are $Q((x-1)/9)$ and $Q((x-7)/27)$ respectively. The shared child alone does not order their mixed fourth moments. [First disagreement under shared outputs](AFFINE-FIRST-FAILURE.md)

## Unrestricted signed contributions that transplant an entire high board

Fix a nondegenerate four-point low **raw** plane $P$ on which one code $F$ passes, its rival fails, and all four displayed arithmetic sections of $F$ equal a common map $V$. On this cylinder, the raw XOR-constrained lifts are unrestricted high raw planes, and the signed contribution in favor of $F$ is exactly $24\,4^{-r}E_{H-r}(V)$ at every $H\ge r$. A low failure cannot be repaired by appending high bits. If both the low raw and winning output planes interlace, every successful extension already interlaces on both sides: projection of a cut rectangle to the low bits is either a cut rectangle or is degenerate. These assertions compare the two codes on the same labeled **raw** triples.

At six bits the entire family with common upper map $Q(X+1)$ and interlacing already present in both low planes consists of three exclusive planes. The following output words are in the order of the given raw words.

| Raw plane | Winning denominator | Four winning outputs | XOR of rival outputs |
|---|---:|---|---:|
| 10, 28, 46, 56 | 9 | 40, 34, 12, 6 | 56 |
| 10, 31, 46, 59 | 9 | 40, 33, 12, 5 | 32 |
| 2, 29, 40, 55 | 27 | 28, 25, 14, 11 | 28 |

The signed difference on their union is precisely $24\,4^{-6}E_{H-6}(Q(X+1))$. The same fixed-depth rule can favor the other side. At width seven there are six positive and twenty negative planes with the same high map. This gives a signed difference of $-14\cdot24\,4^{-7}E_{H-7}(Q(X+1))$ at every larger width. The code groups prefixes by complete tail state and pairs edges by both XORs. Each plane is assigned its smallest raw direction. Reproduce the complete table from this directory with `python3 -B cubic_section_transfer.py 3 10`. [Verifier](cubic_section_transfer.py)

There is a stronger comparison on **common output** planes, using the first cut at which both odd counts and the carry allow this same tail. It sums the signed contributions over every stopping width and has a uniform positive sign. [Stopping theorem and generating functions](SYNCHRONIZED-STOPS.md)

## Why this particular pair meets both the cubic clock and the odd Collatz branch

**PROVED.** Mark any native fixed address $-2^k$, $k\ge0$, and prescribe any single-set-bit parity word $2^m$, $m\ge0$, there. For each $j\ge1$ there is a unique affine input of slope $3^{-j}$ with this mark:
$$
 g_j(x)=\frac{x+2^k}{3^j}-\frac{2^m}{3}
       =\frac{x-z_j}{3^j},\qquad z_j=2^m3^{j-1}-2^k .
$$
Indeed $Q(-2^k)=-2^k$, since after $k$ even steps the orbit is fixed at $-1$. Also $Q^{-1}(2^m)=-2^m/3$, since after $m$ even steps it reaches $-1/3$ and its odd step reaches zero. At a common output word the inverse raw addresses $x'_j$ thus satisfy $x'_{j+1}+2^k=3(x'_j+2^k)$. In the folded circle coordinate this is exactly the critical-value map $R\mapsto R(3-R)^2$. [Cubic trace calculation](CUBIC-CLOCKS.md)

Ask for a digit $d\in\{0,1\}$ on which the $(j+1)$-st code emits an odd step and becomes the $j$-th code **as a map on every remaining bit**:
$$
                 Q(g_{j+1}(2x+d))=1+2Q(g_j(x)).
$$
For $j\ge2$ there is exactly one solution. It is $j=2,k=2,m=1,d=1$, and the two maps are exactly $(x-2)/9$ and $(x-14)/27$. At the first level $j=1$ there are three more solutions, $(k,m,d)=(1,0,0),(0,1,0),(1,1,1)$.

To prove it, use injectivity of $Q$ on the remaining arithmetic starts. The odd branch gives $z_{j+1}=2z_j+3^j+d$; this identity also forces the required low parity. Substituting the marked centers leaves
$$
                  3^{j-1}(3-2^m)=2^k-d .
$$
The right side is nonnegative, excluding $m\ge2$. At $d=0$ the equation is either $2\cdot3^{j-1}=2^k$ or $3^{j-1}=2^k$, giving the two listed first-level solutions. At $d=1$, $m=0$ is impossible by parity (when $k=0$ the right side is zero). For $m=1$ we need $3^{j-1}+1=2^k$. An even positive exponent gives 2 modulo eight and an odd exponent gives 4 modulo eight; the only possibilities are exponents zero and one. This proves the classification.

The two marks have different roles: a one-bit *parity word at a single heap* identifies the machine, while a one-bit *XOR of four outputs* is the rare event in the $11/6$ problem. The defining properties single out the pair independently of any maximum-energy conjecture. Its signed interlaced advantage on the stopping family is a separate theorem.
