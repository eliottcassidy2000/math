# Moving periodic pieces and odd residues above a dyadic cut

Let $p_i$ be the odd primes from $3$, $z_i=\chi_4(p_i)\in\{\pm1\}$, $g_i=(p_{i+1}-p_i)/2$, and $A(d,i)=D^d g_i$ with $Du_i=|u_{i+1}-u_i|$. All cuts below use only the readings whose full supports lie in the specified gap block.

The [deep marker theorem](GILBREATH-DEEP-MARKERS.md) counts edits to one short-period word. It leaves open how different periodic words can be joined. A cut divisible by a large integer gives just such a joining, with a possible change of period **mean** each time the original tape crosses a large gap. We show that very different means are necessary in aggregate. At a dyadic cut one entire parity of the predecessor residue forces all means to coincide.

## A restriction on genuine integer cuts

**PROVED using the analytic inputs of [deep markers](GILBREATH-DEEP-MARKERS.md), including the cited Chen–Gupta–Li preprint.** Fix a small $\epsilon>0$ and write $L=\log N,\ \ell=\log L$. Take any block of $w\ge N^{17/30+\epsilon}$ among the first $N$ gaps. For $1\le d\le\exp(c_\epsilon L/\ell)$ with sufficiently small $c_\epsilon>0$ put
$$
 r=\lceil\log_2(10^4(d+1)L)\rceil,\qquad
 R(d)=
 \begin{cases}
 (C r\log r)^r & r\le L^{1/5},\\
 (C r^2(\log r)^6)^r & r>L^{1/5}
 \end{cases}
$$
for a sufficiently large absolute $C$.

* At **every dyadic** $d$ in this range there are $\gg_\epsilon wd/R(d)$ even cells on row $d-1$. Equivalently, at least that many sign pairs $z_i,z_{i+d}$ are equal. The same lower bound on equal sign pairs holds for **every** $d$ in range, even when there is no single-row interpretation.
* Suppose every row-$d$ reading is divisible by $m\ge2$. The preceding cut is constant modulo $m$. Denote its least nonnegative residue by $c$. If $d$ is dyadic and $c$ is **odd**, then
$$
 \boxed{m\ll_\epsilon R(d).}
$$
For instance for $d\le L^A$ this is at most $\exp(((A+1)/\log 2+o(1))\ell\log\ell)$ for fixed $A>0$. In particular for $d=\exp(o(L/\ell))$ the bound is $N^{o(1)}$ on *every* such block.
* In the same odd-residue case even when $m$ is small, at least $\gg_\epsilon wd/R(d)$ predecessor cells are $\ge c+m$. Thus if the whole cut is in $\{0,3\}$ with a three, and the preceding cut has maximum four, at a dyadic depth there must be at least this many fours. More generally for a $\{0,h\}$ cut with a positive mark and preceding maximum $h+b<2h$, all predecessors are in $\{b,h+b\}$. An odd drop $b$ on a dyadic step requires $h\ll_\epsilon R(d)$.

The condition on $c$ matters. If $c=0$, divisibility extends to the preceding cut. A positive even $c$ can instead allow pieces with different means. The estimates concern the entire local cut, so a maximum elsewhere in the triangle cannot be substituted for its maximum.

## Choosing the modulus at the price of the shift

We give the scale details to justify the $R(d)$ dependence. In the notation of [deep markers, equations (1)–(8)](GILBREATH-DEEP-MARKERS.md), take $v=1$, $0<\eta<\epsilon/10$, $X=p/2$ where $p$ is the last prime of the block, $H=\lfloor X^{17/30+\eta}\rfloor$, and $\theta=10^{-15}\eta$. Then $\log X\asymp L$ and $H=o(w)$. Use the same $Q=X^\theta$, $T=X^{1+4\theta}/H$. The last $w$ units of *physical* length before $p$ lie inside the block. Inside this interval use consecutive complete windows of length $H$, ending at $p$, with union $I$ of length $Y\sim w$.

There exists one squarefree product $M$ of $r$ primes $3\bmod4$ with $q=4M\le\min(Q,R(d))$ such that, writing $h_M=1_{[1,M]}-1_{[2M+1,3M]}$ on residues modulo $q$, we have uniformly for $-1\le a\le1$
$$
 \sum_{p_i\in I} (z_i-a)h_M(p_i)\log p_i
   =(1+o(1))\,Y2^r/\varphi(q). \tag{1}
$$
Only the selection before (6) of the earlier proof changes. We spell it out since the largest permitted modulus in that proof is much more than we need.

* For $r\le L^{1/5}$ choose the first $r+1$ primes $3\bmod4$ and omit one so that the possible Page conductor up to $\exp((\log X)^{1/3})$ does not divide $4M$. Such an omission is possible since the fixed conductors $1,4$ are harmless. Then $4M\le (Cr\log r)^r$ by the prime number theorem in this fixed class. Every divisor of $4M$ lies below the Page cutoff. By the cited zero-free regions, the near zeros have $(1-\beta)\log X>(\log X)^{3/10}$, and the absolute tail bound following (5) of the earlier proof absorbs even a trivial factor $2q$.
* Otherwise choose $r$ primes without replacement from $[Z,2Z]$ in that class with $Z=r^2(\log r)^6$. There are $\gg Z/\log Z$ candidates. The bound on $d$ ensures $4(2Z)^r\le Q$ after reducing $c_\epsilon$. For any eligible squarefree $m'>1$ the probability it divides $M$ is at most $(C_1 r\log Z/Z)^{\omega(m')}$. The probability of including a possible exceptional conductor is $o(1)$. By the character bound (2) in the earlier proof, the expected normalized coefficient of a character of primitive conductor $m'$ or $4m'$ is at most
$$
 C_2\log(2m')\big(C_3/(\log r)^2\big)^{\omega(m')}.
$$
If the conductor exceeds $\exp((\log X)^{1/3})$, a nonzero coefficient requires $\omega(m')\gg L^{1/3}/\ell$. The saving is stronger than $\exp(-L^{3/10})$. This absorbs the polynomial logarithms in the near-zero sum (3) of the earlier proof. Smaller conductors other than the possible exceptional one are covered by the zero-free tail, with bounded expected coefficient. Discarding the exceptional choices still leaves a modulus satisfying (6).

The far-zero and truncation estimates use only $q\le Q$. Sum (8) there over the windows to obtain (1). No assumption on the frequency of transitions between residue classes is used.

## The cost of moving means

**PROVED.** On the consecutive signs inside $I$, fit $K$ successive nonempty intervals by arbitrary periodic sign templates, allowing individual periods up to $4d$, unrelated phases and $E$ sign edits in total. Write $n_j$ for the interval lengths in prime ranks and $a_j$ for the full-period means. For **every** $a\in[-1,1]$ we have
$$
 dK+E+\sum_{j=1}^K n_j|a_j-a|\ \gg\ Yd/q. \tag{2}
$$
In particular arbitrary changes of phase between templates of one common mean require at least $\gg Y/q$ pieces in an exact fit. More generally, in an exact fit with $K=o(Y/q)$ both the positive and negative deviations from the weighted average have total mass $\gg Yd/q$ each.

To see this, center on each interval at its own mean. A period-$P$ template has centered sum of magnitude at most $P/2$ on every substring by the positive-mass calculation in [the finite quarter test](GILBREATH-DEEP-MARKERS.md). Weighting by the monotone logarithm costs at most $\log(2X)$ by summation by parts. Intersecting the $K$ intervals with the nonzero pieces of $h_M$ creates at most $2Y/q+4+K$ pieces. Each edit costs at most $2\log(2X)$. The cost of replacing the means by $a$ is at most $\log(2X)\sum_j n_j|a_j-a|$. Thus (1) gives
$$
 \frac{Y2^r}{2q}
 \le \log(2X)\left(2d(2Y/q+4+K)+2E+\sum_j n_j|a_j-a|\right).
$$
Since $\log(2X)\le2L$ eventually, $2^r\ge10^4(d+1)L$, and $Y/q\to\infty$, this implies (2). The two deviations about the weighted average are equal in total absolute value, proving the last assertion. Counting template pieces without their means would lose a term that can be as large as the whole block.

## Application to sign pairs and cut gcds

Split the signs immediately before $z_{i+d}$ for each equality $z_{i+d}=z_i$ with both sites in $I$. On any resulting interval, $z_{i+d}=-z_i$ whenever both sites lie in it. Each interval therefore fits a template of period $2d$ and mean zero, including short intervals by filling in unused phases. With $E=0$ and $a=0$, (2) gives $\gg Y/q$ equalities. In fact one gains the factor $d$ as follows. For any sign substring $J$ in $I$,
$$
 2\left|\sum_{i\in J}z_i\right|
 \le 2d+2\#\{i:i,i+d\in J,\ z_i=z_{i+d}\}.
$$
Add its shift by $d$ on the overlap, paying at most $2d$ at the ends. This bound also holds on all suffixes of $J$ with the same right side, so it survives logarithmic weighting at a factor $\log(2X)$. Apply it to each nonzero piece of $h_M$ and use (1) at $a=0$. The end costs are absorbed just as above. The pieces are disjoint and we get $\gg Yd/q$ equalities.

If $d$ is dyadic, $A(d-1,i)\bmod2$ is the XOR of the two prime labels $(p_i-1)/2$ and $(p_{i+d}-1)/2$ modulo two, since $(1+S)^d=1+S^d$ for the forward shift $S$. Thus the equalities are precisely even predecessor cells. If $m$ divides the whole row-$d$ cut, consecutive predecessors are congruent modulo $m$ whether their difference is positive or negative. For odd $c$, every even one is at least $c+m$. Each is supported on $d$ gaps, one of which must be at least $m$ because maxima never increase. Each gap can support at most $d$ of these witnesses, and the sum of gaps inside $I$ is at most $Y/2$. Hence $Yd/q\ll dY/m$, proving $m\ll q$. The statement about the maximum drop uses the same reasoning with $m=h$.

## What a large divisor forces at arbitrary depth

**PROVED.** For any $d$ in range suppose a common divisor $m$ of the cut satisfies $m/R(d)\to\infty$. Split the consecutive signs in $I$ at every gap $g_i\ge m$. There are at most $1+Y/(2m)=o(Y/q)$ pieces. On each piece the row-$d$ readings are strictly below $m$, so they all vanish. Modulo two the sign labels are then killed by $(1+S)^{d+1}$ there. Raising the order to the next power of two gives a sign period $P\le2(d+1)\le4d$. A shorter piece fits by arbitrary completion.

These are exact fits. Their period means **must vary** as in (2). Even after discarding pieces shorter than $c_0dm/R(d)$, for a sufficiently small fixed $c_0>0$, there remain at least $\gg Yd/R(d)$ sites in pieces with mean above the original weighted average and as many below. Indeed at most $O(c_0 Yd/R(d))$ sites are discarded, since a single piece is impossible by (2), hence $m\le Y/2$. Each site can carry at most two units of deviation. The retained lengths exceed $4d$ eventually, so their period means are determined by the actual tape.

**OPEN.** This last alternative does not exclude oscillating means. In particular for a dyadic cut and even predecessor residue, a long low-gap piece can have period $d$ with nonzero mean, as opposed to the forced opposite signs at distance $d$ in the odd-residue case. The theorem does not give gcd one at the larger depths or settle the staircase.
