# A fair closing arc whose path and stopping time can be announced

**PROVED.** Given independent tournament arc orientations with a common unknown bias, one can select a Hamiltonian path whose closing arc is fair even after its vertex order and the time of selection are announced. Among schedules depending only on the first constant run, requiring this fairness and the AMM deadline of twice the run length uniquely forces the dyadic schedule. The result covers schedules with arbitrary, possibly disconnected, sets of run lengths sharing each time.

## How many independent closing arcs fit in one tournament?

Fix $k\ge3$. Use $k+2$ vertices $s,h,e_1,\ldots,e_k$. Orient $s\to h$, $h\to e_i$, and a directed cycle through all $e_i$ in the given order. Fix every other arc except the $k$ pairs $\{s,e_i\}$. Put $X_i=1$ when $e_i\to s$. For each $i$ the path starting $s,h$ and following the cycle from the successor of $e_i$ through $e_i$ is Hamiltonian in **every** completion. It closes precisely when $X_i=1$. Thus all $2^k$ patterns occur on the same fixed collection of vertex orders. The capacity $k=N-2$ at order $N\ge5$ is sharp for independently assignable endpoint edges with one common start. If all $N-1$ edges incident with $s$ were free, the completion orienting them all into $s$ would destroy every path starting there.

An online version uses three initial auxiliary vertices on the cycle. Insert each new $e_i$ between the last cycle vertex and the first one, retaining all old arcs. Its two new cycle arcs have prescribed orientations. Fix all other new arcs deterministically except $\{s,e_i\}$. Thus at every finite time $t\ge1$ each of the $t$ exposed bits has a path spanning the **current** host of order $t+5$. A previously selected index can be read again on the final larger host using the longer path to the same endpoint.

## A public dyadic choice

Assume the $X_i$ are iid with $\Pr(X_i=0)=p$, $0<p<1$. Write $n$ for the first constant-run length and $m$ for the power of two with $m\le n<2m$. On a nonconstant stream inspect the first $2m$ bits. This time is online because the first disagreement has arrived by then. Apply the dyadic compression from the repository's solution of AMM 12592(a). Group adjacent symbols in aligned pairs, repeatedly collapsing all pairs if each consists of equal symbols. At the first level with an unequal pair, select its leftmost such pair. In the original word this gives two adjacent opposite constant blocks of the same length $r$. Announce the Hamiltonian path for the index of the first symbol in the left block. Its physical closing orientation equals that symbol. [THM-2225, dyadic critical-run extractors](../../../01-canon/theorems/THM-2225-dyadic-critical-run-extractors-and-cyclic-checksum-shell-bisection.md) · [Glazer's AMM 12592, p. 291](https://sites.math.rutgers.edu/~zeilberg/EM26/AMM326.pdf#page=3)

**Conditional fairness.** One may disclose the path, $2m$, $r$, the position of the deciding pair, the total number of ones, and every raw bit outside its two blocks. Swap the two constant blocks. The dyadic pairing levels, leftmost deciding interval, reported index and weight all remain fixed. The interval is either inside the second half of the word or is the whole word, since its alignment and power-of-two length prevent it from crossing the midpoint otherwise. Hence the swap preserves the shell of words whose first $m$ bits are constant and whose first $2m$ bits are nonconstant. It exchanges the orientation of the selected closing arc. The two words have equal probability for every $p$, so conditioning on any positive-probability value of the listed data leaves both orientations equally likely. The graph observations here are the fixed scaffold and the named path order. The selected endpoint orientation remains hidden.

Restart on the next unread bit for each of $d$ outputs. Announce the final host size and the $d$ spanning path orders at this size. Each individual swap leaves its block length, all later boundaries and all $d$ reported indices invariant. The $d$ disjoint swaps commute and make a free action of $(\mathbb Z/2)^d$ on each orbit. Every output vector appears exactly once per orbit with equal probability. Thus the $d$ closures are jointly independent and fair even after announcing all the preceding per-block data. Within each output's word, the disclosed raw bits exclude its own two deciding blocks. No disclosure reveals a deciding block of any output. This is an experiment over newly sampled orientations. Reusing a fixed arc would give its same bit each time.

## Exactly which sets of critical values can share a public time?

Let $D$ be a nonempty finite set of positive critical values, restrict to the event $n\in D$, and use a common integer time $t\ge1+\max D$. Put

$$
 g_D(x)=\sum_{n\in D}x^{n-1}\quad\text{over }\mathbb F_2 .
$$

**PROVED.** The following are equivalent.

1. There is a deterministic binary output at time $t$ that is fair given $n\in D$ for all $p$.
2. The length-$t$ words with $n\in D$ split into equal-weight pairs. A selector can announce a path index and its two candidate words, and its closing arc is still conditionally fair.
3. $g_D(x)=g_D(1+x)$, equivalently $g_D\in\mathbb F_2[x(1+x)]$.

To prove necessity, fairness forces the signed number of words of each weight to vanish. The polynomials $p^{t-j}(1-p)^j$, $0\le j\le t$, are linearly independent, as is seen by dividing by $p^t$ and using $(1-p)/p$ as variable. Thus every weight class must have even size. Conversely pair distinct words of each weight in any fixed order. For an input announce its unordered pair and the first position where those two words differ. That position is invariant under the pair swap and its closing arc changes, proving both sufficiency and the public-path assertion.

For the parity test set $x=\Pr(0)$ formally and use characteristic two, so the other symbol has weight $1+x$. The total probability polynomial of the event $n\in D$ reduces to

$$
 \sum_{n\in D}\big[x^n(1+x)+(1+x)^n x\big]
 =x(1+x)\big[g_D(x)+g_D(1+x)\big].
$$

Padding to length $t$ multiplies each term by a power of $x+(1+x)=1$. The degree-$t$ Bernstein monomials remain linearly independent over $\mathbb F_2$, using the same change of variable in its rational function field. Hence the displayed polynomial vanishes exactly when all weight-class sizes are even. Finally every polynomial is uniquely $A(y)+x B(y)$ with $y=x(1+x)$, by $x^2=x+y$ and the distinct even and odd leading degrees. Translation by 1 fixes $y$ and adds $B(y)$ to this expression. This proves the characterization.

An additional geometric or arithmetic observation can be included in the test. At a fixed public $t$, let $B(w)$ be any deterministic finite boundary record of the length-$t$ word. A conditionally fair closing arc can be selected given $n\in D$ and $B(w)$ exactly when *each* cell of $(B(w),\operatorname{wt}w)$ contains an even number of words in the event. Necessity uses Bernstein independence separately at each boundary value. Sufficiency pairs words within those smaller cells and announces their first differing position. For a simple failure, the shell with $m=1$ gives the pair $01,10$. Disclosing their common weight preserves its fair choice. Disclosing the first symbol leaves singleton cells. This is also the distinction in the repository's Collatz example where equal weight can conceal different arithmetic endpoint classes. [AMM and the Collatz carry condition](../amm12592_collatz_carry_guard_20261130/README.md)

### Why several fair bits need a stronger test

Suppose $k$ output bits must be the raw closing orientations of $k$ distinct announced indices, with a fixed polarity at each index. For a finite common input length, conditional uniformity for every bias and every disclosed boundary value is possible if and only if each joint cell of boundary value and Hamming weight can be partitioned into sets of $2^k$ words, each set admitting a single ordered $k$-tuple of indices whose coordinate projections run through all binary outputs exactly once. For necessity, subdivide by the announced index tuple. Coefficient comparison for every bias forces all $2^k$ output multiplicities to agree separately at each weight. Collect one word of each output at a time. Conversely announce the tuple for the class containing the input. Every class has equal-likelihood representatives of all the outputs, so it remains uniform under that announcement. The argument assumes that any other disclosed data are included in the cell.

Divisibility of the cell size by $2^k$ suffices for an abstract rank-based output. It can fail for physical raw orientations. The four words of length four and weight one have four equally likely ranks. Two distinct raw coordinates can never read $11$ in the standard common polarity. Even if some coordinate polarities are complemented in advance, the projection onto any two positions still has just three distinct patterns. Restarting the one-bit extractor on disjoint words supplies the full set of joint patterns by independent swaps. This distinction matters when the output has to be the closing edge itself. [Related carry-preserving rank extraction](../amm_fresh_hamilton_closure_cube_20261130/README.md)

## A sharp span and uniqueness of the schedule

Write $a=\min D$, $b=\max D$. If the criterion holds, $g_D$ has a zero of order $a-1$ at both $0$ and $1$ (with order zero allowed). Therefore

$$
 b\ge 2a-1.
$$

At equality the only possible polynomial is $[x(1+x)]^{a-1}$, which indeed works. Its cell consists of $a+j$ where the one-bits of $j$ form a subset of those of $a-1$. For example the nonconsecutive set $\{5,9\}$ is balanced at time 10, and every $\{n\}$ for $n\ge2$ fails at every finite common time. This extends the contiguous balanced-block classification to general finite cells. [THM-3007, dyadic block rigidity](../../../01-canon/theorems/THM-3007-dyadic-block-rigidity-for-critical-run-extractors.md)

Suppose an online rule stops at a finite deterministic time $\tau(n)$ depending only on the critical value. Require exact fairness conditional on its public stopping time. Such a rule necessarily waits for the first disagreement. Stopping on any all-zero prefix of length $j$ would give its deterministic verdict probability at least $p^j\to1$ as $p\to1$, contradicting unconditional fairness. The all-one prefix follows by symmetry. Thus $\tau(n)\ge n+1$. Each nonempty time fiber $D$ with minimum $a$ must have $\tau(a)\ge1+\max D\ge 2a$. The minima are unbounded since each finite time fiber is finite. Thus no such schedule has $\tau(n)\le Cn+O(1)$ for $C<2$. If $\tau(n)\le2n$ for every $n$, every fiber attains its minimum possible span. The fiber containing 1 is $\{1\}$. The next one is $\{2,3\}$. Inductively the smallest unassigned value is $a=2^j$, and all integers $0,\ldots,a-1$ are bit submasks of $a-1$. The fiber must be $[a,2a)$ and its time $2a$. The dyadic choice above realizes precisely this unique schedule.

The original AMM question requires ordinary fairness. Part (a) asks for at most $2n$ flips and part (b) for exactly $\max(2,2n-1)$. The latter time identifies $n$. For any fixed $n\ge2$ and any finite $t\ge n+1$, conditional on critical value $n$ the word $0^n1\,0^{t-n-1}$ has probability

$$
 \frac{p^{t-n-1}}{1+((1-p)/p)^{n-1}}\longrightarrow1
 \quad (p\to1).
$$

A deterministic answer cannot stay fair under that announcement. This leaves the original part (b) solution intact. Its unconditional verdict can always be displayed on the host by finding an observed arc of the required value, since the observed prefix contains both symbols. The conditional construction above supplies the additional public-information guarantee.

**FINITE-EXACT.** Run the companion checker for literal tournament completions, invariant dyadic pairs, the two-block independence test, and the complete finite-cell polynomial test. [Exact checker](extractor.py)
