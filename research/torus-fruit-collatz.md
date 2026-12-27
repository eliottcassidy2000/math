# Fruit scores detect polygon edges, and dyadic knots pair the two Collatz signs

**PROVED.** The fruit test below works on the [paired floor sums](torus-eleven-cycle.md#2-keep-the-pairs-in-the-three-floor-sums) at every odd size. The second result identifies which signed multiplication table at a dyadic knot can have prime modulus and gives an integer predecessor on the opposite branch. Both statements concern labelled data. They imply no convergence theorem, prime-count conjecture or Hamiltonian coverage claim.

## 1. A fruit test for adjacency

Let $n\ge3$ be odd and $1\le j\le (n-1)/2$. Put $N=n-2$, $k=j-1$,
$T=N(N+1)/2$, $s=\gcd(n,j)-1$, $\delta=[n\mid j^3]$. The three paired readings are
$$
 (x,y,z)=(A_j,B_j,H_j)=(U-d,Y,U+d),\qquad
 U=2T+\delta,\quad Y=T+s,\quad d=3k(N-k).
$$
Here $d$ is three times the crossing count. Read these as the pair sums
$(b+c,c+a,a+b)$ in the [fruit problem](../05-knowledge/results/fruit_tetrahedron_smith_20261206/TETRAHEDRON.md). Inverting gives
$$
 (2a,2b,2c)=(Y+2d,2U-Y,Y-2d).
$$
Thus positive fruits exist exactly for $2d<Y$. They are integral without rescaling exactly when $Y$ is even. Otherwise doubling suffices. In particular at odd primes the unscaled integrality test is $p\equiv1\pmod4$.

**For positive fruits the score $F=a/x+b/y+c/z$ is an integer exactly for adjacent vertices.** More precisely $2\le F<13/6$, with equality at 2 precisely for $j=1$. At adjacency the primitive fruit triple is $(1,3,1)$, and the fourth signed conductance closing the three in series is $-1/(1/x+1/y+1/z)=-T/2$ in the original units.

To prove it put $e=2Y-U=2s-\delta$. Then $0\le e\le2k$ since $\delta=1$ forces $s\ge1$. Also $3/2\le U/Y\le2$ since $T\ge3k$, and $U>d$ since $d\le3N^2/4$. From $2(F+3)=(x+y+z)(1/x+1/y+1/z)$ we obtain
$$
 F-2=\frac{(9Y-2U)d^2-Ue(2U-Y)}{2Y(U^2-d^2)}.
$$
For $k=0$ both numerator terms vanish. For $k\ge1$ we have $N\ge3$, $k<N/2$, $d>3kN/2$ and $Y\le N(N+2)/2\le5N^2/6$. Thus
$$
 (9Y-2U)d^2>\tfrac{45}4 Y k^2 N^2,
 \qquad Ue(2U-Y)\le12kY^2\le10kYN^2.
$$
This proves strictness even with both composite corrections. For the upper bound put $r=U/Y$. Increasing $d/Y$ to $1/2$ strictly increases the score to
$r-1/2+1/(r-1/2)\le13/6$.

At prime size the excess simplifies to $5d^2/[2(4T^2-d^2)]$. At 11 only adjacency passes the triangle test since $T=45$ and $d(2)=24$. At 23 the next two chords pass with $T=231$ and $d=60,114$ but both fail the integer score test. The positivity restriction matters. The same rational formula allows negative fruits when a triangle inequality fails.

## 2. The two omitted copies on the imaginary axis

The [earlier signed rails](../05-knowledge/results/simplex_tournament_mod18_20261205/GHOST-COLLATZ-TWIN-RAILS.md) and the concurrent [quarter-turn criterion](../05-knowledge/results/moore57_overlap_20261227/FRUIT.md#real-and-imaginary-copies-of-the-two-signed-maps) give related conventions. The [endpoint bit](torus-eleven-wedge.md#a-hamiltonian-endpoint-bit-determines-the-first-parity-split) uses the shortcut obtained by halving immediately after an odd step.

Use the full integer map $C_\epsilon(x)=x/2$ for even $x$ and $3x+\epsilon$ for odd $x$, where $\epsilon=\pm1$. Identify the two zeros. For $x\ne0$ put $n=|x|$ and $\sigma=\epsilon\operatorname{sgn}x$. Place the point at $z=x$ if $\sigma=1$ and $z=ix$ otherwise. Writing $u=z/n$, the resulting four rays carry a single map
$$
 D(0)=0,\qquad D(z)=
 \begin{cases}
 z/2 & n\text{ even},\\
 3z+\bar u & n\text{ odd}.
 \end{cases}
$$
Indeed $\bar u=\sigma u$. The real rays carry positive $3x+1$ and negative $3x-1$, the imaginary rays negative $3x+1$ and positive $3x-1$. Each nonzero orbit stays on its ray. The antipodal map commutes with $D$. The quarter turn has a measurable discrepancy
$$
 D(iz)-iD(z)=\begin{cases}0 & n\text{ even},\\ -2i\bar u & n\text{ odd}.\end{cases}
$$
The imaginary coordinate is a sign label. It gives an exact embedding of the integer graphs without imposing a complex analytic continuation.

Following the [odd table convention](collatz-two-sided-odd-tables-one-bit-seam-eighth-density.md), attach $m_\sigma=4n+\sigma$ to this step. For even $n$ the least nonnegative solution of $2v\equiv n\pmod{m_\sigma}$ gives the new magnitude. For odd $n$ the entry $3n$ followed by adding $\sigma$ gives it because $0<3n+\sigma<m_\sigma$. Both the prime and composite tables implement the step. Only the prime tables have every nonzero multiplier row a permutation, since a row $a$ has $m/\gcd(a,m)$ distinct outputs. The magnitude and table together forget the antipodal sign.

## 3. The opposite branch at each dyadic knot

Take $n=2^{b-2}$, $b\ge3$. Of $2^b\pm1$ the unique size coprime to three has sign $\sigma=(-1)^b$. Set $Q=(2n+\sigma)/3$, a positive odd integer. Then
$$
 m_\sigma=6Q-\sigma,\qquad
 Q\xrightarrow{C_{-\sigma}}2n\xrightarrow{C_{-\sigma}}n .
$$
This follows by substitution. In general replacing 1 by an odd positive offset $H$ gives $4n+\sigma H=6Q-\sigma H$ and $3Q-\sigma H=2n$ whenever $Q=(2n+\sigma H)/3$ is a positive integer. The ordinary table indexing uses $H=1$.

* For even $b\ge4$, $m_+=2^b+1\equiv17\pmod{24}$ and $Q=(m_++1)/6\equiv3\pmod4$. Primality requires $b$ a power of two, by factoring out an odd exponent. These are the Fermat candidates.
* For odd $b\ge3$, $m_-=2^b-1\equiv7\pmod{24}$ and $Q=(m_--1)/6\equiv1\pmod4$. Primality requires $b$ prime, by factoring a difference of powers. These are the Mersenne candidates.

Thus the residues 1 and 7 modulo 8 specify opposite signs on these dyadic knots. At $n=1$ both 3 and 5 are prime. At $n=32$ the pair is $127=6\cdot21+1$ and $129=3\cdot43$, with the opposite step $21\to64\to32$. At $n=16$ we have $11\to32\to16$ on the minus branch, while $65=6\cdot11-1$ is composite.

For any square node $n=v^2$ we have $m_+=|2v+i|^2$ and $m_-=(2v-1)(2v+1)$. On the plus table $2v$ implements a quarter turn since $(2v)^2=-1$ modulo $m_+$. The example 65 already admits that turn. More generally for $b\ge3$ the order of 2 is exactly $2b$ modulo $2^b+1$ and exactly $b$ modulo $2^b-1$, by size up to the first possible return and the congruence at exponent $b$. Only the first orbit contains $-1$, because $2^{b-1}<2^b-2$. This specializes the sign criterion of [THM-4792, merged sheets](../01-canon/theorems/THM-4792-two-sheets-mod-odd-m-merged-centre-reflections-unit-shift-and-alternation-classification.md). The stronger Fermat primality criterion of [THM-4800, Pépin and the valuation-two branch](../01-canon/theorems/THM-4800-pepin-as-the-valuation-two-collatz-branch-trivial-cycle-half-turn-fermat-line-arc-mersenne-mirror.md) uses the different multiplier $3/4$ about the fixed point 1.

## 4. Smoothing while retaining the integer data

The [earlier graph](../05-knowledge/results/dyadic_zeckendorf_ternary_smoothing_20261207/README.md) had unit ramp slope. For the requested slope $1/h$, normalize $L(1)=0$ and put
$$
 L(x)=j+\min(x/h-1,1),\qquad h=4^j,\quad h\le x\le4h,\quad j\ge0 .
$$
The left ends of ramps are precisely the even-$b$ knots, and the left ends of plateaux the odd-$b$ knots. Direct substitution gives $L(4x)=L(x)+1$ and $L(x)+L(2x)=1+\ell(x)$, where $\ell$ interpolates $\log_2 x$ linearly between dyadic samples.

For a monotone $C^\infty$ interpolation preserving every integer sample and every plateau, choose $0<\rho<1/2$. Take a smooth nondecreasing cutoff $\beta$ equal to zero for $t\le0$ and one for $t\ge\rho$, for instance the normalized integral of $\exp(-1/[t(\rho-t)])$ on $(0,\rho)$ extended by zero outside for the integrand. On a ramp write $t=x-h$. In $j+t/h$ replace $t$ by $t\beta(t)$ for $t\le\rho$ and by $h-(h-t)\beta(h-t)$ for $t\ge h-\rho$. Both joins are flat to all orders at the adjacent plateaux. Monotonicity follows from $\beta(t)+t\beta'(t)\ge0$. A slope above $1/h$ somewhere on each ramp is necessary to achieve the full rise 1.

Keeping exact dilation as well would force equality with $L$ on the dense set of $k/4^j\ge1$ for integers $k,j\ge0$, hence everywhere by continuity. The corners rule out that combination. A fixed fractional collar width $\rho h$ instead, using $\beta(t/h)$ at the left and $\beta((h-t)/h)$ at the right, preserves dilation and the dyadic samples but can move interior integer samples.

## Reproduction

Run `python3 -B 04-computation/experiments/torus_fruit_collatz.py` from the root.
See the [checker](../04-computation/experiments/torus_fruit_collatz.py) and
[exact results](../04-computation/experiments/torus_fruit_collatz.txt).
