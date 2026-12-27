# A sharp signed halving rate and the two missing heights

**PROVED.** The largest asymptotic mean number of halvings on a positive odd orbit avoiding one, allowing an independent sign at each step, is $8/5$. Two returns starting at 7 use opposite sides of 21. One attains the bound. A family of actual tournament counts follows these signed returns to arbitrary finite depth. Its outputs show why contraction of a prescribed word alone cannot force equality of integer heights.

## Two returns with the same marked fork

For odd $x>0$ choose $s=\pm1$, write $k=v_2(3x+s)$ and send $x$ to $y=(3x+s)/2^k$. This groups the halvings on the [signed rays](torus-fruit-collatz.md#2-the-two-omitted-copies-on-the-imaginary-axis). Changing signs is an extra choice. Mark each input by $(x,3x)$, recording the common center of the two numerators. Two legal returns are

| Word | Signs | Halvings | Odd inputs and output |
|---|---|---|---|
| $A$ | $--$ | $2,1$ | $7,5,7$ |
| $B$ | $++++-$ | $1,1,2,3,1$ | $7,11,17,13,5,7$ |

The starting value is forced by this coincidence. Before the common final step the two formulas are $(3x-1)/4$ and $(81x+73)/128$. Equating them gives $15x=105$. Thus the input and the center are $(7,21)$, precisely the two known exclusions of [THM-1370, Hamiltonian spectrum](../01-canon/theorems/THM-1370-h-spectrum-omits-7-21-all-n.md). In particular $21-1=4\cdot5$ and $21+1=2\cdot11$. The number 21 cannot itself be a returning odd state, since every output is prime to three.

The full affine returns are
$$
 A(x)=7+\tfrac98(x-7),\qquad B(x)=7+\tfrac{243}{256}(x-7).
$$
They commute. A nonempty word with $a$ short and $b$ long returns has $m=2a+5b$ odd steps and $K=3a+8b$ halvings. Its real multiplier is $3^m/2^K$. The inverse affine map contracts the 2-adic integers by $2^{-K}$, as in [THM-4471, fixed-point audit](../01-canon/theorems/THM-4471-kawasaki-fixed-point-collatz-proof-refuted.md). The forward word has exact domain of legal positive odd inputs $x\equiv7\pmod{2^{K+1}}$. Indeed differences from the displayed trajectory are multiplied by $3/2^k$ at each step. The congruence keeps every output odd, and the final output being odd forces the congruence.

The four plus steps of $B$ realize the proposed digit comparison. While $x\ge3$, each pre-halving ratio $3+s/x$ is at most $10/3$. Thus $K\ge7$ over four such steps ensures strict descent since
$$
 (10/3)^4=125\cdot80/81<125=128-3.
$$
Here $7\to5$ in exactly seven halvings. The next minus step restores 7. The identity $2^{10}-10^3=8(128-125)$ measures the same margin.

## A uniform bound and a Banach contraction

Work on $D=\{x\ge5:x\text{ odd},\ 3\nmid x\}$ and discard arrows to 1. Every orbit avoiding 1 enters $D$ after at most one step. For a path of $m$ steps put $K_m=\sum k_j$. Its multiplicative weight is
$$
 W=2^{5K_m-8m}(x_m/x_0)^5
   =\prod_{j<m}\frac{(3+s_j/x_j)^5}{256}.
$$
**For all paths in $D$, $W<161/100$.** To see this, list $u_i=7,11,13,17,19,23,25,29,31,35,\ldots$ in increasing order, omitting even integers and multiples of three. For distinct inputs the weight is at most
$$
 P_m=\prod_{i=1}^m\frac{(3+1/u_i)^5}{256}.
$$
The only allowed factor at 5 uses the minus sign and is smaller than each factor on this list. The factors decrease through one between 31 and 35. Direct integer products give $P_9<161/100$ and $P_{30}<97/100$ with $u_{30}=95$. On a simple cycle the weight is an integral power of two, hence at most one because $161/100<2$. Erasing simple cycles leaves a path with distinct inputs and can only increase its weight. This proves the bound.

Consequently every orbit avoiding one satisfies $\limsup K_m/m\le8/5$, sharply by repetition of $B$. The successive blocks $BA,B^2A,B^3A,\ldots$ also attain the limiting mean and visit each side of 21 infinitely often, since the shorter words have zero limiting frequency. For the usual plus process, reaching one is equivalent to $\limsup K_m/m>8/5$, and also to the proposed $\liminf K_m/m>\log_2(10/3)$, since every subsequent $k$ at one equals two. Neither inequality is assumed for arbitrary starting values.

For either **constant** sign the weighted operator on the complete space of bounded real functions on $D$,
$$
 (L_s f)(x)=\frac{(3+s/x)^5}{256} f(y),\qquad f(1)=0
$$
(using zero extension), satisfies $\|L_s^{30}\|_\infty\le97/100$. Indeed every constant-sign simple cycle has weight at most $1/2$. For the minus sign all factors are below one. A plus cycle with weight one would use an input at most 31, and each such member of $D$ reaches 1 within 39 odd steps by direct iteration. A repeated input among thirty steps therefore costs at least a factor of two, leaving weight at most $161/200$. Otherwise apply $P_{30}$. Thus the map $f\mapsto g+L_s^{30}f$ is a Banach contraction for every bounded $g$. It controls weighted paths. An escaping orbit could keep surviving while its weight decays.

**FINITE-EXACT.** The [checker](../04-computation/experiments/torus_signed_contraction.py) also finds exactly eight simple signed cycles attaining $8/5$ up to rotation. All contain $11\to17$. Such a cycle must have length divisible by five, less than 30 and minimum at most 31. Start at this minimum and test both successors, forbidding repetitions before closure. A prefix of weight $w$ can be pruned when $wP_r<1$ for every admissible remaining length $r$.

**The edge forced by equality.** Let $N_m$ count uses of $11\to17$ in a length-$m$ path. Along every sequence of prefixes of one orbit in $D$ for which $K_m/m\to8/5$,
$$
 \frac1{10}-o(1)\le N_m/m\le \frac15+o(1).
$$
Both extremes occur. Indeed, erase simple cycles and let $R$ count all steps outside the eight equality cycles, including the residual path. With $q=97/100$, any simple piece of length $r\ge30$ has weight at most $P_r\le q^{r/30}$ by decreasing geometric means. Shorter nonequality cycles cost at most $1/2\le q^{r/30}$. A shorter residual path costs at most $161/100$. Thus $W\le(161/97)q^{R/30}$. Since $x_m\ge1$ and $x_0$ is fixed, the assumed mean forces $R=o(m)$. Every remaining cycle has length five or ten and uses the edge exactly once. Repeating an example of either length gives sharpness.

**Exact word count.** Let $C_n$ count signed walks from 11 back to 11 in $5n$ odd steps and $8n$ halvings. They automatically avoid one, which is absorbing. Then
$$
 C_0=1,\qquad C_1=6,\qquad C_n=6C_{n-1}+2C_{n-2}\quad(n\ge2).
$$
In a closed walk of weight one, erasing any simple cycle must remove weight one because the remainder also has weight at most one. A first return to 11 in such a walk cannot repeat any internal vertex, since that would give a simple equality cycle missing 11. Thus cutting at 11 gives unique concatenation into the six short and two long cycles in the census, rotated to start at 11. The growth factor per five steps is $3+\sqrt{11}$.

## Actual tournament counts at every precision

Take a transitive chain and one apex beating exactly the ones in $11\,0^r\,1010$ for $r\ge1$. Its height is
$$
 h_r=7+33\cdot2^r.
$$
In the [apex formula](torus-eleven-wedge.md#6-both-prescribed-lanes-on-the-finite-examples) each inversion at distance $d$ contributes $2^{d-1}+[d=1]$ above the initial one. The suffix alone gives 9. The prefix contributes $3(2^r-1)+1$ against the zero run and $30\cdot2^r$ against the suffix. The boundary $r=0$ gives 39 instead. An ordinal sum with a directed triangle realizes $3h_r$ since the two component paths concatenate. Both marked coordinates are therefore genuine heights.

Take $r=27n+1$ for $n\ge1$. Every ordering of $n$ copies of $A$ and $3n$ copies of $B$ is legal at $h_r$. All $\binom{4n}{n}$ words give
$$
 7+66\cdot2^{27n}\quad\longmapsto\quad 7+66\cdot3^{17n}.
$$
The real multipliers $(3^{17}/2^{27})^n$ tend to zero. The absolute output errors grow without bound. The initial errors tend to zero 2-adically and the final errors tend to zero 3-adically. Thus even many legal, contracting addresses on actual input heights can share one growing integer error. The construction makes no tournament claim for intermediate or terminal odd states. The orbit and spectrum problems remain open.

Run `python3 -B 04-computation/experiments/torus_signed_contraction.py` for the [exact output](../04-computation/experiments/torus_signed_contraction.txt).
