# Every target has a window of exact successors with a free middle

**PROVED.** Use the [diagonal pair](chan-pak-terminal-scale-dichotomy.md#the-second-construction). The number of ordinary prefix paths with both later slots started is $C=4842$. Let
$$
 N=2r+k+2,\quad r\ge1,\quad k\ge0,\qquad C3^{N-1}\le T\le C3^N .
$$
For every real $T$ in that interval choose the same two guards for every middle word of length $k$. The boards have $N+11$ vertices. For **each fixed first row** in that middle, every second row with $J=0$ gives a pair of ordinary integers $H,H+2$ with
$$
                       |H-T|\le17954\cdot 2^r3^{N-r}.             \tag{1}
$$
The exact number of choices is given by [the sharp conditional count (6)](chan-pak-alternating-endpoints.md#keeping-the-whole-first-row). For **every** such first row at least
$$
                 \gg 2^{k/4}/\sqrt{k+1}                          \tag{2}
$$
**distinct** lower integers occur in (1). When the middle is off-center there is also a criterion below for every choice in an entire subinterval of sites to give a distinct integer.

Taking $r=\lfloor(N-2)/2\rfloor$ gives an exact successor pair at distance $O(T^{\log_3\sqrt6})$ from every sufficiently large target, because the ranges join at their endpoints. The exponent is the [two-end precision exponent](chan-pak-two-apex-23-61.md), here with the exact difference two. This is weaker in precision alone than the [binary cube-root windows](chan-pak-seven-unrestricted-cube-root.md). The point of (1) is the independent four-letter middle, the uniformity in its named first row and the ability to count different integers.

## A ternary address with binary choices

After the fixed initial zero of the diagonal construction append $N$ letters
$$
                    0^r\ 0\ w\ 0\ t,\qquad |t|=r .
$$
The first bit of $t$ is zero at every site. The second bit read from the right is $1-V_i$, with $V_1=1$. Thus the last site is zero. The local calculation [equation (4)](chan-pak-terminal-scale-dichotomy.md#the-exact-binary-expansion) needs just one final zero for the diagonal pair. Equivalently, for a nonempty chain $y$ after the initial zero it gives half-gain
$$
   1-u_{\rm last}-v_{\rm last}
        +2\sum_i u_iv_i-\sum_i(u_i v_{i+1}+v_i u_{i+1})
$$
with the adjacent sum stopping before the last site. Hence the two separator zeros give $1+J(w)$. No balancing choice in $w$ changes the guard.

For the address keep $\rho=2/3$ and put
$$
                 D_r=\sum_{i=1}^r V_i\rho^{i-1}/3 .
$$
The target $T/(C3^N)$ belongs to $[1/3,1]$. Choose the first digit one. Thereafter, for remaining normalized address $z\in[0,1]$, take $V_i=[z\ge1/3]$ and replace $z$ by $(3z-V_i)/2$. This stays in $[0,1]$. Consequently $0\le T/(C3^N)-D_r\le\rho^r$.

The two fixed prefix rows after the initial zero each have mass $C$ at states where the middle and final slots are already started, and $B=8270$ elsewhere. These are finite sums of the [slot counts](chan-pak-eight-vertex-area.md#why-one-edge-of-the-walk-survives), checked below. For the active mass all $N$ sites can go independently into three slots. If both slots just before the apices receive a site in the final guard, acceptance is exactly the last-site test before apex $b$, since $a$ loses to every guard site. The probability of passing that test with its tested slot present is $D_r$. The other tested slot is absent with probability $\rho^r$. Thus the active mass contributes $C3^N(D_r+O(\rho^r))$ with error constant one. For a remaining state at least one later slot cannot start in the first $r$ zeros. These states contribute at most $B2^r3^{N-r}$. Adding the digit error proves (1) with $2C+B=17954$.

## Separating actual integer readings

For a whole chain let $U,V$ denote its first and second **loss** rows from right to left. Let $P(U,V)$ be the probability that two specified colors of a uniform three-coloring are present and their first sites from the right pass their respective loss tests. For an initial state $s$ define $\lambda_s$ to be the probability that each still unstarted later slot appears and passes its start test from the **left**. For the lower prefix row $d$ put $\Lambda=\sum_s d_s\lambda_s$. The [two-end decoupling estimate (3)](chan-pak-adaptive-marked-cut.md#decoupling-the-first-and-last-contacts) gives
$$
       H/3^N=\Lambda P(U,V)+O(N\rho^N),\qquad
                   C\le\Lambda\le C+B.                           \tag{3}
$$
The same estimate applies state by state because some of the start tests may simply be omitted. More explicitly, a start completion at $i$ can overlap the end tests only if a required start color was missing in the first $i-1$ sites and a required end color is missing in the final $N-i$ sites. The disjoint-site product costs $O(\rho^{N-1})$ for that $i$ in either the joint or the independent experiment. Missing slots cost $O(\rho^N)$. If two words agree through $L$ positions from the left, their $\Lambda$ values differ by $O(\rho^L)$.

For fixed $U$ the exact coefficient of $V_i$ in $P$ is
$$
              \rho^{i-1}(p+O(2^{1-i}))/3,\qquad
              p=\sum_j U_j2^{-j}\ge1/2,                          \tag{4}
$$
with error constant one. Before the first site of the second color the other two colors are independent fair choices at each site. Only the missing tail of their binary address can contribute error. The last letter guarantees the lower bound on $p$.

Fix all letters except second bits at every other middle position whose right indices lie between 9 and $\lfloor N/2\rfloor-c$, with $c$ a sufficiently large absolute constant. There are at least $k/4-O(1)$ such positions. A first difference from the right at $i$ separates the two values of $P$ by $\gg\rho^i$ since later weights sum to at most $4/5$ of the initial weight before the small relative errors of (4). Changes in $\Lambda$ are $O(\rho^{N/2+c})$ and the error in (3) is smaller still for large $N$. Thus two settings have distinct lower counts. Among all successful second rows, some fixation of the other bits leaves $\gg2^{k/4}/\sqrt{k+1}$ successful settings by the conditional count and averaging. This proves (2), with bounded widths absorbed in the constant.

## A contiguous interval of injective bits

Allow a longer left zero guard of length $s\ge r$, so $N=s+r+k+2$. The same bound (1) holds. Fix an arbitrary first row of the middle. There is an absolute $c_0$ such that **every** second row gives a different lower count if
$$
          r\ge k\log_2 3+c_0,\qquad s-r\ge k\log_{3/2}3+c_0.   \tag{5}
$$
This includes unsuccessful settings, so imposing $J=0$ retains exactly the number of distinct successes given by (6) in the linked conditional count.

Indeed by (4) a difference of end readings is
$$
     \tfrac13 p\rho^{r+1}\sum_{j=0}^{k-1}\delta_j\rho^j
                     +O(\rho^r 2^{-r}),\qquad \delta_j\in\{0,1,-1\}.
$$
The nonzero polynomial has absolute value at least $3^{1-k}$ at $2/3$. Clear the denominator and remove the lowest power of two in the first nonzero term. The remaining integer is odd. Thus the first margin of (5) controls the coefficient error. The second controls both $O(\rho^s)$ from the start and $O(N\rho^N)$ from (3) against $\rho^r3^{-k}$. This proves the claimed injectivity. The argument can also be applied with other bits held fixed outside the changing interval, using the actual distances to the two ends in (5), provided the last letter remains zero.

## A sufficient condition for the quotient

For $k\ge1$, the number of successful middle words is at least $2^k\binom{k-1}{\lfloor(k-1)/2\rfloor}$. If $r=\lfloor\beta N\rfloor$ then this lower bound exceeds the entire number of possible integers in (1) by an exponential factor whenever
$$
                0<\beta<\frac{\log(4/3)}{2\log4-\log(3/2)} .
$$
This follows by comparing $(1-2\beta)\log4$ with $\log3-\beta\log(3/2)$. Collisions are then compulsory, and mere average multiplicity says nothing about holes. The exponent of (2) concerns a separated subset.

For an odd integer $T$ it now suffices to hit its residue modulo **one** even modulus exceeding $17954\cdot2^r3^{N-r}$ inside this single addressed family. Inequality (1) forces quotient zero in that case. **OPEN.** We do not have this residue theorem or a bound on the largest hole smaller than two. The available [Pollock residue theorem](chan-pak-two-apex-pollock-staircase.md) allows the size and address to change with the modulus. Applying it without preserving (1) would lose the conclusion. The concurrent [area pulse construction](chan-pak-area-residue-pulses.md) leads to [residue swaps inside a prescribed window](chan-pak-interior-residue-window.md) for moduli coprime to six, still too small to remove the quotient.

**FINITE-EXACT.** Run `python3 -B 04-computation/experiments/chan_pak_guarded_height_windows.py`. The [checker](../04-computation/experiments/chan_pak_guarded_height_windows.py) computes the two masses, tests all successful middles through length five at the two extreme targets and midpoint with $r=3$, and constructs pairs near three larger targets using only integer arithmetic. At $N=48$, $r=17$, $T=2C3^{47}+1$ it enumerates every second row at three first rows of length 12.

| first row | successful words | distinct lower counts |
|---|---:|---:|
| $0^{12}$ |4096|4096|
| $(10)^6$ |462|462|
| $(1100)^3$ |924|924|

These examples are centered, outside the sufficient margins (5). No universal injectivity inference is made from them.
