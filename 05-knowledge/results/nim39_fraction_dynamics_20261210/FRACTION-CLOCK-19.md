# A smallest positive FRACTRAN clock for the two readings at 19

Can the actual positive integer register of an ordered fraction machine advance the balanced inverse-Collatz slope and the staircase-fork reading at every firing, forever? Use only the native primes 2 and 3, and require $4/3$ itself to be used. Every reduced instruction on the designated cycle must multiply the residue modulo 19 by $4/3=14$, which has order 18. We count the height of a reduced instruction $a/b$ as $\max(a,b)$. On each positive register of the cycle, its residue and its square realize the two normalized walk readings after marking the starting phase. [Native 19-phase transfer](SNAKY-CLOCK.md) · [First-applicable fraction semantics](MACHINE.md)

**PROVED.** A single instruction cannot give a nontrivial cycle. With two instructions the least possible reset exponent is 17 and the least possible largest instruction height is $4^{17}$. With any number of instructions the sharp minimum largest height is just **64**. It is realized with three instructions in this priority order:
$$
                         3/64,\qquad 4/3,\qquad 9/2 .
$$
Every positive 2,3-smooth register other than 1 eventually enters the same 18-cycle for this list. Its smallest register is 3 and largest 192. The other working ordering, $4/3,3/64,9/2$, has largest register 256.

For two instructions the product on a closed orbit is one. If the native ratio fires $k$ times and the other $l$ times, valuation at 3 forces $k/l=b$ a positive integer, so the other fraction equals $(3/4)^b$. The marked slope condition requires $b+1\equiv0\pmod{18}$. Starting at $3^{17}$ with $4/3$ first attains the bound. For the arbitrary-length lower bound, $2^i3^j\equiv14\bmod19$ is equivalent to $i+13j\equiv7\pmod{18}$. Among reduced 2,3-smooth fractions of height at most 64 the only possibilities are $4/3,9/2,3/64$, the last appearing exactly at 64. Below this height every enabled multiplier is larger than one. Unused instructions on a cycle can be removed.

To see the actual priority behavior, write the register as $2^x3^y$. The three valuation increments for the native, $9/2$, and $3/64$ are $(2,-1),(-1,2),(-6,1)$. All three must fire on a cycle: their positive relation in lowest terms uses them 11, 4 and 3 times. If $9/2$ precedes $3/64$, the latter is shadowed. If $3/64$ comes first but $9/2$ precedes $4/3$, the power of 2 eventually drops below six and never again reaches six, since any increase comes from a state with zero power of 2. This leaves just the two stated orders. For $4/3$ first, observe the first return to $y=0$. It sends $x\mapsto x-4$ for $x\ge6$ and $x\mapsto x+3$ for $1\le x\le5$, a rotation of the eventual seven-state interval $2,\ldots,8$. For $3/64$ first, observe when only $9/2$ is enabled. This happens eventually for every nonunit start: before that point $x+2y$ drops by four at a $3/64$ move and is fixed at a $4/3$ move, while consecutive native moves exhaust $y$. At these returns $y=0$ and $1\le x\le5$. After $9/2$ the new value of $x+2y$ is $x+3$. Reduce it by four whenever it is at least six during normalization: with total below six the reset is impossible, and with total at least six the native moves eventually make it available. This gives the four-state return cycle $2,5,4,3$, and a direct replay gives the 18 physical firings and the claimed peak.

**FINITE-EXACT with a sharp lower witness.** If the resource is instead the *largest register ever visited on the cycle*, the unrestricted minimum is **144**. There is just one cycle attaining it up to phase, realized by $1/72,3/64,4/3,9/2,128/1$ in that order. The last fraction is an always-enabled fallback. If all denominators must exceed one, the minimum becomes **192**, realized by the height-64 machine above.

Every cycle must see residue 11, and its least positive 2,3-smooth representative is 144. For the stronger claim exhaust the finite sets of smooth registers at the four caps $143,144,191,192$. At each cap at least one residue has at most one representative, so a simple cycle must visit each residue exactly once. For each possible choice $n_i$ in residue $14^i$, the required multiplier is uniquely $f_i=n_{i+1}/n_i$ in lowest terms. Put a precedence edge from $f_i$ to every distinct required multiplier whose denominator divides $n_i$. A priority order exists precisely when the graph is acyclic. Testing every choice gives respectively $0,1,1,2$ realizable cycles, of which $0,0,0,1$ have all denominators greater than one. This is an exact native ordered-program search; no additional instructions can repair a cyclic precedence constraint. Run `python3 -B 05-knowledge/results/nim39_fraction_dynamics_20261210/fraction_clock_19.py`.

## Adding 37 costs a factor of $2^{28}$ without changing the period

**PROVED.** On a closed positive 2,3-smooth register require every executed fraction to mark $4/3$ simultaneously modulo 19 and 37. With an arbitrary number of priority instructions, the least possible largest instruction height is now **$2^{34}$**, also the least possible peak register. The clock still has period 18 on its residues: $4/3$ has order three modulo 37. Compared with the 19-only minimum 64 this additional marking costs a factor of $2^{28}$.

Indeed $2$ has orders 18 and 36 respectively, and $3=2^{13}\bmod19$, $3=2^{26}\bmod37$. For a reduced multiplier $2^i3^j$ the two congruences reduce independently to
$$
                    i\equiv2\pmod{36},\qquad j\equiv-1\pmod{18}.
$$
Subtracting the two original exponent equations modulo 18 gives the second congruence, and substitution into the equation modulo 36 gives the first. In fact $2,3$ furnish independent coordinates on the entire unit group modulo $19\cdot37$. Closing the cycle requires a step with negative $i$, hence $i\le-34$. Such a step needs denominator and current register at least $2^{34}$. Start at $3^{17}$ with $4/3$ first and $(3/4)^{17}$ second. Seventeen increasing native steps reach $2^{34}$, then the reset closes the cycle.

More generally suppose two primes $p,s$ generate independent cyclic subgroups of units of orders $aL,bL$ in a modulus, $a,b\ge1$, $L\ge2$. Require $p^a/s^b$ at every step modulo that modulus with $p,s$-smooth registers. On a cycle some $p$-exponent must decrease by at least $a(L-1)$, and some $s$-exponent must increase by at least $b(L-1)$. Thus the sharp minimum for *both* largest instruction height and largest visited register is $\max(p^{a(L-1)},s^{b(L-1)})$. The same native-first, single-reset construction achieves both.

## The extra 61-read measures the total number of prime factors

**PROVED with a finite-exact 90-step witness.** Requiring the actual same $4/3$ multiplier also at 61, the sharp minimum largest instruction height over any ordered list jumps to
$$
                         H=2^{70}3^{19}=1,372,156,149,022,926,053,959,960,363,008 .
$$
The marked period becomes 90. Here $2$ has order 60 and $3=2^6\bmod61$, so $4/3$ has order 15. Write $i=2+36a$, $j=-1+18b$ as forced by the other two reads. The third read is precisely $a+3b=0\bmod5$, or equivalently
$$
                    i+j\equiv1\pmod{90}.
$$
Thus on the pair-marked instructions, the 61-read sees the new order-five part of the **total valuation**. Put $x=v_2(n)$, $y=v_3(n)$. The progress counter $x+y$ goes up by 1 modulo 90 at every step and must occasionally drop by at least 89 on an integer cycle.

For a drop greater than 89 the reduced denominator is at least $2^{179}>H$. For a drop of 89, $i=2+36a$, $j=-89-i$. At $i\le-106$ the denominator is at least $2^{106}>H$. At $i\ge-34$ it is at least its value at $i=-34$, since moving a unit of negative valuation from base two to base three increases the denominator until all the negative valuation is at three, and further increases only raise its negative exponent. The remaining allowed value is $i=-70$, giving $(i,j)=(-70,-19)$ and denominator $H$. This proves the lower bound independent of scheduling.

For attainment use the following exponent pairs in priority order, from register $3^{26}$:
$$
              (-70,-19),\quad(-34,35),\quad(38,-37),\quad(2,-1).
$$
An instruction $(i,j)$ means the reduced fraction $2^i3^j$ and is enabled exactly when $x+i,y+j\ge0$. The first-enabled loop returns to $(0,26)$ after 90 firings, using the four instructions $1,33,30,26$ times respectively. The residues guarantee exact period; the returned positive register certifies closure. Below $H$ the three smaller candidates at this height all increase $x+y$ by exactly one. The largest-register optimum is derived below. Run `python3 -B 05-knowledge/results/nim39_fraction_dynamics_20261210/fraction_clock_703.py` for the orbit and an independent enumeration of every admissible fraction up to $H$.


**The complete resource tradeoff (FINITE-EXACT).** With the same three markings there are exactly two Pareto-optimal pairs of (largest instruction height, largest register on a cycle):
$$
                  (2^{70}3^{19},\ 2^{70}3^{36}),\qquad(2^{106},\ 2^{106}).
$$
The first is attained from $3^{17}$ with $(-70,-19),(38,-37),(-34,35),(2,-1)$ in that order. The second is attained from the same start by $(-106,17),(2,-1),(-34,35)$, used once, 87 times and twice, respectively. In particular the previous four-rule height optimum and the absolute peak-register optimum require different choices. Three rules suffice to attain the lower peak.

To bound the peak independently of scheduling, assign a register $(x,y)$ its class $(x\bmod36,y\bmod18,x+y\bmod90)$. Every step adds $(2,-1,1)$, so the 90 successive signatures are necessary on any cycle. Among smooth registers below $2^{106}$ there are **zero** complete signature orbits. At $2^{106}$ there is precisely one. These statements need only enumerate the nonnegative $x,y$ with $2^x3^y$ below the cap. For the remaining tradeoff, the only legal instructions of height strictly below $2^{106}$ are the four from the short program and $(74,17)$. The negative total step and the native rule must both occur. At each ordering of each such subset, follow the first-enabled map on all smooth registers up to $2^{70}3^{36}$, stopping at the first escape, halt, previously processed state or repetition. Across these graphs, every cycle using the native rule has peak at least the displayed cap. The explicit short program reaches it. This exhaustive upper sublevel and the independent lower sublevel certify the entire frontier. [Exact finite replay](fraction_clock_resources.py)

## Exactly two primes can read the missing order-five part of total valuation

**PROVED.** Among all extra prime moduli, exactly **61 and 181** impose precisely the condition $i+j=1\pmod{90}$ on the instructions already marking $4/3$ at 19 and 37. These are the actual hypotenuses of the two upper prime polygons in the tree: $(11,60,61)$ and $(19,180,181)$. The two primes give identical legal fraction sets and therefore the identical sharp resource frontier above. On their own the native multiplier has different orders, 15 and 10. [Prime-leg ray and the solids](../prime_cycle_surfaces_20261207/SHAPE-CLOCK.md#where-the-five-polygons-occur-on-the-actual-primitive-pythagorean-tree)

Indeed on the previously marked coset let the residual extra character be $(a,b)\mapsto (2^{36})^a(3^{18})^b\bmod p$. Its kernel is exactly $2a+b=0\bmod5$ if and only if $3^{18}$ has exact order five and $2^{36}=(3^{18})^2\bmod p$. Necessity follows by testing $(0,1)$ and $(1,-2)$, and these conditions suffice. Euclidean division gives
$$
 \gcd\big(3^{36}-2^{36},\,1+3^{18}+3^{36}+3^{54}+3^{72}\big)
      =11041=61\cdot181 .
$$
Both primes pass the order test. The 19/37 marking initially supplied the lattice; neither of the two hypotenuses was imposed in this selection.

There is a complete classification for **any** extra modulus $m$ coprime to six. Its residual phase factors through the total $2a+b$ precisely when $m\mid3^{36}-2^{36}$, by testing $(1,-2)$. The factorization is squarefree:
$$
 3^{36}-2^{36}=5\cdot7\cdot13\cdot19\cdot37\cdot61\cdot73\cdot181\cdot577\cdot1009 .
$$
The remaining read is then exactly $i+j=1\pmod{18r}$ for $r=\operatorname{ord}_m(3^{18})$. The prime contributions to $r$ in this factor order are $2,1,1,1,1,5,2,5,8,28$; take the least common multiple over the primes dividing $m$. Thus precisely 48 moduli, including both primes, supply exactly $r=5$: choose a nonempty subset of $\{61,181\}$ and any subset of $\{7,13,19,37\}$. The largest possible total refinement is $r=280$. To obtain precisely $r=56$ one must include both 577 and 1009 and neither 61 nor 181; the least modulus doing this is 582,193. An extra modulus outside this divisor lattice measures information that the total valuation cannot supply.

### What the five Platonic hypotenuses together measure

**PROVED.** Keep the 19/37 pair and mark all five actual hypotenuses $5,13,25,61,181$ of the prime-leg triangles. The entire seven-modulus requirement reduces to
$$
                        i=2\pmod{180},\qquad j=-1\pmod{180}.
$$
At 13 both residual generators are one. At 5 the condition is already supplied by 25. The two upper hypotenuses read the same total. At 25, $2$ has order 20 and $3=2^7$; hence $36a+126b=0\pmod{20}$, equivalently $6a+b=0\pmod{10}$. Together with $2a+b=0\pmod5$ this says exactly $5\mid a$ and $10\mid b$, giving the claim. Among the five, the cube's composite hypotenuse is the sole one whose residual read fails to factor through the total $2a+b$: $(i,j)=(2,-1)$ and $(38,-37)$ have the same total but different residues at 25.

The exact least instruction height is $3^{179}$ and the exact least peak register is $2^{178}3^{90}$, attained simultaneously with three priority instructions. Some positive ternary increment is necessary and is at least 179, proving the height lower bound. For the register bound take the 90 consecutive phases whose ternary valuation residues modulo 180 descend from 179 to 90. Their binary valuation residues run through every residue of one parity, including 178 or 179. At that phase the register is at least $2^{178}3^{90}$.

Start from $3^{179}$ and use $(-178,-1),(-178,179),(2,-1)$ in that order. The native step fires 89 times to reach $(178,90)$. The first reset sends it to $(0,89)$; 89 native steps reach $(178,0)$ and the second reset returns it to $(0,179)$. The two native runs increase the register monotonically. This attains both lower bounds and realizes exact native period 180. The five polygon choices therefore determine two independent valuation counters on a positive priority machine, with a different mathematical role for the cube. [Exact integer replay including the gcd](fraction_clock_703.py)

### Equal phase periods can have exponentially different resource costs

**PROVED, one finite residue coverage check.** Replace the cube's hypotenuse 25 by the tetrahedron's 5 in the complete bank. The positively marked output still has exact period 180: both 5 and 25 give order four to $4/3$, while the bank without either has period 90. With only the 5-read, the least instruction height falls from $3^{179}$ to **$3\cdot2^{178}$**, and the least peak register falls from $2^{178}3^{90}$ to **$2^{178}3^{18}$**. Both new minima are attained on the same three-rule program.

Modulo 5 the residual condition on $a,b$ is simply $2\mid b$. Put $b=2k$. The higher hypotenuses still require $a+k=0\bmod5$. Thus the increments satisfy $i=2\bmod36$, $j=-1\bmod36$ and $i+j=1\bmod180$. A cycle needs a total-valuation drop of at least 179. At a drop of 179 the smallest possible denominator occurs when $i=-178,j=-1$: increasing $i$ transfers negative valuation from the less expensive base two to three, while $i\le-214$ already costs more. Larger drops are at least 359. The cube restored precisely one more index-five condition on the lattice of allowed instructions. This accounts for a height cost ratio of $(3/2)^{178}$ though the two phase circles have equal length.

Start at $3^{17}$ with $(-178,-1),(2,-1),(-34,35)$ in that order. Before successive firings of the last rule the valuation pairs are $(34,0),(70,0),(106,0),(142,0),(178,0)$. The final native run reaches $(178,18)$, where the first rule returns to $(0,17)$. The 180 steps use the three rules once, 174 times and five times. The largest register is $2^{178}3^{18}$. For its lower bound the signatures $(x\bmod36,y\bmod36,x+y\bmod180)$ must contain a full orbit under addition of $(2,-1,1)$. Enumeration of all nonnegative smooth registers below this exact cap gives zero complete orbits, and including the cap gives one. The code counts only these finite residue classes for the lower bound, independently of any instruction ordering. [Both resource frontiers and exact coverage checker](fraction_clock_resources.py)

### An exact resource theorem for independent valuation counters

**PROVED.** Let $P=p^a,Q=s^b$ for distinct primes $p,s$, positive $a,b$ and integer $L,M\ge2$. Suppose the permitted fractions are exactly the $p,s$-smooth multipliers whose valuation increments satisfy $i=a\pmod{aL}$ and $j=-b\pmod{bM}$. Require a closed orbit of a positive priority machine on which the native $P/Q$ actually fires. The smallest possible largest visited register is
$$
             \boxed{\displaystyle
             \frac{P^{L-1}Q^{M-1}}{\min(P,Q)^{\gcd(L,M)-1}} .}
$$
At most four priority instructions attain it. This gives the two-clock and all-hypotenuse peak minima as substitutions $(P,Q,L,M)=(4,3,18,18)$ and $(4,3,90,180)$.

For the lower bound write the raw valuations as $au+r, bv+s_0$ with $0\le r<a$, $0\le s_0<b$. The fixed residues contribute only a positive multiplicative factor. At each firing the reduced residues $(u\bmod L,v\bmod M)$ advance by $(1,-1)$. Write $g=\gcd(L,M)$. By the Chinese remainder theorem every orbit consists of all pairs with $u+v=c\pmod g$. In the canonical rectangle their maximum $P^uQ^v$ is
$$
 P^{L-1}Q^{M-1}/\min(P,Q)^t,\qquad t=(L+M-2-c)\bmod g,\quad 0\le t<g .
$$
Indeed the two deficits from the top corner must sum to $t$ modulo $g$. The smallest cost of those deficits is achieved by placing all $t$ steps on the less expensive axis, which fits because $t<L,M$. The best orbit has $t=g-1$, or $c=-1\bmod g$.

For attainment take zero residues $r,s_0$, use the progress variables $u,v$ in this rectangle, and order the four instruction increments in *units of $a,b$* as
$$
              (1-L,-1),\quad(1-L,M-1),\quad(1,-1),\quad(1,M-1).
$$
The first two rules implement the wrap when $u=L-1$. The first and third use ordinary subtraction when $v\ge1$; the remaining choice wraps at $v=0$. The first enabled rule thus performs the exact pairwise modular update on the physical prime valuations. Start on the optimal orbit. It visits $(0,g-1)$ if $g\ge2$, and $(0,1)$ if $g=1$, so the native rule fires. This proves attainment under first-enabled semantics with the same peak forced by the residue orbit.
