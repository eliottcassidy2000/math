# Which backwards graph edges actually belong to directed triangles?

Let $G$ be a diameter-two Moore graph of degree $d\ge3$, on $n=d^2+1$ vertices. Choose a linear order. Orient graph edges backwards and missing edges forwards, obtaining the tournament $T$. Call a graph edge *unwitnessed* if it lies in no cyclic triangle of $T$.

**PROVED.** Over all orders, the number of unwitnessed graph edges takes every integer from $0$ through $d+1$ for $d=3,7,57$, conditional on existence at 57. Consequently **92,567 through 92,625** are exactly the possible numbers of actual Moore edges lying in a cyclic triangle at degree 57. There is an explicit order in which every actual edge has at least **110 distinct third vertices** witnessing it. Thus all surviving graph edges still belong to cyclic triangles after any deletion of at most 109 vertices. A random order gives at least 45 witnesses per actual edge with probability greater than 11.9%. These counts are about participation in local cycles and do not classify Hamiltonian totals.

## Two sites control all missing witnesses

For a graph edge $x<y$ the real arc is $y\to x$. Its witnesses $z$ are exactly the graph neighbors of $x$ before $x$, the neighbors of $y$ after $y$, and sites strictly between $x,y$ adjacent to neither. Triangle-freeness makes the two private neighborhoods disjoint and gives the stated orientations. In particular an unwitnessed edge runs between a graph local minimum $x$ and a graph local maximum $y$, and all interior sites belong to $N(x)\cup N(y)$.

**Every local minimum precedes every local maximum.** This holds along their edge if adjacent, and through their common neighbor otherwise. Let $a$ be the last local minimum and $b$ the first local maximum. Suppose $x<y$ is unwitnessed with $x\ne a$ and $y\ne b$. Then $x<a<b<y$. Since two local minima are independent, $a$ must neighbor $y$. Similarly $b$ must neighbor $x$. An edge $ab$ would close a quadrangle. If $ab$ is missing, its common neighbor lies strictly between $a,b$ and cannot neighbor $x$ or $y$, by triangle-freeness. This contradicts the interval condition. So **each unwitnessed edge uses $a$ or $b$**. If $ab$ is missing there are none: an edge from $a$ to a later maximum has $b$ in its interval, and an edge from an earlier minimum to $b$ has $a$ in its interval. In either case the interval criterion would force $ab$.

When $ab$ is present, let $U$ consist of the other endpoints of unwitnessed edges at $b$ and $V$ the other endpoints at $a$. All $U$ lie before $a$, all $V$ after $b$. No $u\in U$ neighbors $v\in V$, since $u,b,a,v$ already form a path of length three. We claim $\min(|U|,|V|)\le1$. Otherwise take the first $u\in U$, the last $v\in V$, and different $u'\in U,v'\in V$. The common neighbor $w$ of $u',v'$ satisfies $u'<w<v'$. It cannot equal $a,b$. It sees neither $a$ nor $b$ by triangle-freeness, since it sees $v'$ and $u'$ respectively. It cannot see $u$, since $u,u'$ already share $b$, or $v$, since $v,v'$ already share $a$. Yet the intervals of the unwitnessed edges $ub$ and $av$ cover all of $(u,v)$. This excludes $w$ and proves the claim. Counting the central edge, at most $(d-1)+1+1=d+1$ graph edges are unwitnessed.

## Realizing every value

A spanning path order, if available, witnesses every graph edge: its first and last vertices are the only possible local minimum and maximum. If they are adjacent, there is a middle site adjacent to neither, since $n>2d$. There is also a direct zero construction without any spanning-path theorem. Choose nonadjacent sites $a,b$ with sole common neighbor $w$. Put $N(b)\setminus\{w\}$ first, then $a,w,b$, then $N(a)\setminus\{w\}$, then the rest. Every site before $b$ sees a later neighbor. The site $w$ sees $a$ earlier and $b$ later, and $b$ is a local maximum. The site $a$ is a local minimum, and all other minima must precede $b$. Thus $a,b$ are the last minimum and first maximum. They are nonadjacent, giving zero.

Fix an edge $ab$ and now write $U=N(b)\setminus\{a\}$, $V=N(a)\setminus\{b\}$. To attain $d+1$, choose $v\in V$ and order the blocks
$$
 U,\quad a,\quad b,\quad N(v)\setminus\{a\},\quad v,\quad\text{remaining vertices}.
$$
The displayed blocks are disjoint by girth five. All $ub$, together with $ab$ and $av$, are unwitnessed. The upper bound forces equality.

For a requested $1\le k\le d$, choose $S\subset U$ with $|S|=k-1$ and put $R=U\setminus S$. Choose distinct $u_1,u_2\in U$ and distinct $v_1,v_2\in V$. Let $z_i$ be the common neighbor of $u_i,v_i$, which are nonadjacent by girth. These $z_i$ are outside $\{a,b\}\cup U\cup V$, and any $t\in U$ sees at most one of them, since every pair of sites of $U$ already shares $b$. Choose $w_t\in N(t)\setminus\{b,z_1,z_2\}$ for each $t\in R$. These choices exist at $d\ge3$ and are distinct. Use the block order
$$
 (w_t:t\in R),\quad R,\quad S,\quad a,\quad b,\quad z_1,z_2,\quad\text{remaining vertices}.
$$
The first local maximum is $b$, and the last local minimum is $a$. At $b$, exactly $ab$ and the edges from $S$ are unwitnessed. Each $t\in R$ has its earlier neighbor $w_t$. For each $v\in V$, one of $z_1,z_2$ is adjacent to neither $a$ nor $v$, since $a,z_i$ already share $v_i$. It occurs between $a$ and $v$. The two-site theorem excludes all further unwitnessed edges.

## A branch order giving 110 witnesses simultaneously

Use the rooted model with 57 heads and $q=56$ leaves in each branch. Split the branches into two consecutive groups of 28 and 29. Put the 29 heads of the second group first, then the 28 leaf blocks of the first group, the root, the 29 leaf blocks of the second group, and finally the 28 heads of the first group. A root–head edge spans at least 28 full leaf blocks entirely neutral to both its endpoints. Each head–leaf edge spans every leaf block in the opposite group, each of which has at least 55 neutral leaves.

Choose the order inside each leaf block successively. Transport the preceding block's order across the direct matching. In the new block, optionally swap its first two leaves so the leaf matched directly to the *last* leaf two blocks back is not first. There is only one forbidden choice. Thus in a consecutive matching each target rank is at least its source rank minus one. In a separation-two matching the last leaf never goes to the first.

For a real leaf edge from block $j$ back to block $i$, put $r=j-i>0$ and write $l,t$ for its two ranks in blocks $i,j$. Count the neighbors of the earlier endpoint in the $i-1$ earlier leaf blocks and the neighbors of the later endpoint in the $d-j$ later leaf blocks, where $d=57$. In each of the $r-1$ middle leaf blocks the two graph neighbors of the endpoints are distinct by triangle-freeness, leaving $d-3$ neutral leaves. In the two endpoint blocks every intervening leaf is neutral, giving $(q-l)+(t-1)$. Finally there is one additional witness. Within the first group the later endpoint's head follows it, within the second group the earlier endpoint's head precedes it, and across the two groups the neutral root lies between. In total the edge has at least
$$
 d-r-1+(r-1)(d-3)+(q-l)+(t-1)+1
$$
witnesses. For $r=1$ the ranks satisfy $t-l\ge-1$, giving at least $2d-4=110$. For $r=2$ the two endpoint remainders sum to at least one, again giving $2d-4$. For all $r\ge3$ the bound is already at least $3d-9=162$ without either remainder. This is a lower bound on the optimum over all orders. The best attainable minimum is open.

## How often forty-five witnesses occur

The following distribution applies to every edge of **any** triangle-free $d$-regular graph on $n$ sites in a uniformly random order. Give sites independent uniform real ranks. Relative to the two sorted endpoint ranks let $L,S,R$ be the lengths before, between and after them. The triple has the uniform Dirichlet distribution on the simplex, with parameters $(1,1,1)$. Put $a=d-1$ and $b=n-2d$. Conditional on the three lengths, the witness count is the sum of independent binomial variables
$$
 \mathrm{Bin}(a,L)+\mathrm{Bin}(a,R)+\mathrm{Bin}(b,S).
$$
In particular the probability of zero equals $2\int_{0<x<y<1}(1-x)^a y^a(1-y+x)^b\,dx\,dy$. All integrands in the following exact computation are nonnegative.

Assign the $a$ private neighbors of the earlier endpoint to left, right and middle gaps with counts $(i,j,k)$. Uniform Dirichlet mixing makes these counts equiprobable, each with probability $1/\binom{a+2}2$. Given these counts, the second private group has counts $(u,v,w)$ with probabilities
$$
 \frac{\binom{i+u}{u}\binom{j+v}{v}\binom{k+w}{w}}{\binom{2a+2}{a}}.
$$
This follows by integrating the multinomial probability of the next group against the updated Dirichlet density, equivalently by drawing from a Pólya urn with current counts $(i+1,j+1,k+1)$. The two groups have produced $h=i+v$ witnesses already and have placed $s=k+w$ sites in the middle. The remaining $b$ sites contribute exactly $c$ more witnesses with probability
$$
 \frac{\binom{s+c}c\binom{2a-s+1+b-c}{b-c}}{\binom{2a+2+b}{b}}.
$$
Summing products gives a finite rational formula. Multiply by $nd/2$ for the expected number of true edges at or under the chosen witness threshold. At degree 57 the expectations are as follows.

| Witness threshold | Expected edges at or below it |
|---:|---:|
| 0 | $1.3879253062\times10^{-33}$ |
| 44 | $0.8800943509$ |
| 45 | $1.5430567461$ |

**FINITE-EXACT lemma and existence consequence.** The [integer replay](cyclic_arcs_check.py) checks the inequalities $0.880<E_{44}<0.881$ and $1.543<E_{45}<1.544$ by exact fractions. At least $1-E_{44}>11.9\%$ of all orders simultaneously give at least 45 witnesses to every true edge. The explicit branch order above exceeds the random-order guarantee. Given the graph, assigning successive ranks to minimize the conditional expectation also gives a deterministic choice: its terminal integer count cannot exceed the initial value below one. Run `python3 -B cyclic_arcs_check.py`; it also compares the full one-edge law against all orders of the five-cycle, six-cycle and cube, checks all five possible missed-arc totals on Petersen, and directly counts witnesses in the constructed branch orders at all 50 Hoffman–Singleton roots.
