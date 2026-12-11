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
