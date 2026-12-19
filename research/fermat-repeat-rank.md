# A one-bit repeat test for the whole Fermat rank obstruction

**PROVED.** Write
$$
 k=2^n,\quad m=k/2,\quad Q=2^m,\quad P=Q^2+1,\quad
 N=Q^2/(2k),\quad L=N/2,\qquad n\ge3 .
$$
Use the binary field of $Q$ elements and let $\operatorname{Tr}$ be its absolute trace. The following test uses neither signed target positions nor knowledge of which conjugate must arrive. Put
$$
 {\cal C}=\{c\ne0:\operatorname{Tr}(c)=\operatorname{Tr}(1/c)=1\}.
$$
For each such $c$ start $(S,V)=(1,c)$ and update both entries simultaneously by
$$
           (S,V)\mapsto\big(S(S^2+V+1),\,V(V+S+1)^2\big).
$$
At date $L$ inspect **only the bit** $[V_L=1]$.

$$
 \boxed{\ P\text{ prime}\quad\Longleftrightarrow\quad
                         V_L(c)=1\ \text{for all }c\in{\cal C}.\ }     \tag{1}
$$

Equivalently put
$$
 A(X)=1+\sum_{j=0}^{m-1}X^{2^j},\quad
 G(X)=\gcd\big(A(X),X^{Q/2}A(1/X)\big).
$$
Compulsory rank deficiency is exactly **nonzero remainder of $V_L(X)+1$ modulo $G(X)$**. Here the simultaneous update starts at $(1,X)$, and reduction modulo $G$ after each arithmetic operation is exact. Indeed $A$ has simple roots precisely at the trace-one elements. In contrast, when using just the [single trace polynomial and its derivative](fermat-trace-polynomial.md), reduction before differentiation requires keeping extra information. One must work modulo $G^2$ to retain the first derivative modulo $G$ by that method.

This all-seed test and the [two-value test at one seed](fermat-trace-pair.md#a-compulsory-repeat-in-one-coordinate) have different quantifiers. A single miss certifies a composite. A single hit without the phase condition does not establish (1). The degree of $G$ and the clock $L$ are both enormous. **OPEN** is proving nonvanishing for every $n\ge33$.

## Why the phase can be dropped

On the [ordered trace pair](fermat-trace-pair.md) write $\Phi$ for tripling and $D(u,w)=(w,u^2)$. They are commuting permutations. A first-coordinate repeat means $\Phi$ leaves the first coordinate unchanged on this step, and similarly for the second. At the level of pairs the two repeat sets are
$$
 {\cal A}=\{(c,c^{-2}):c\in{\cal C}\},\qquad
 {\cal B}=\{(c^{-1},c):c\in{\cal C}\}.
$$
They are disjoint, nonempty, and $D$ exchanges them. Nonemptiness follows since the two trace conditions each hold at $Q/2$ sites in a universe of $Q-1$. The [reciprocal trace and norm](fermat-trace-polynomial.md#reciprocal-trace-and-norm) carry the second-coordinate seed to $(1,c)$, with $V=1$ exactly at a first-coordinate repeat and $S=1$ exactly at a second-coordinate repeat.

If $P$ is prime, $\Phi^L$ is an odd power of $D$, giving (1). If $P$ is composite, the 2-part of $R=\operatorname{ord}_P(3)$ is at most $2^{k/4-1}$ by [the deep factor bound in the rank proof](fermat-rule90-tripling.md#3-full-period-exact-rank-and-the-actual-squaring-times). Thus $\Phi^L$ has odd order. If every second repeat were sent to a first repeat, the finite sets would have to be exchanged, by equal sizes and commutation with $D$. An odd-order permutation cannot exchange two disjoint nonempty sets.

This gives a complete classification for any positive lag $s$ divisible by $2^{k/4-1}$. At a composite the same impossibility holds. At a prime simultaneous exchange occurs **exactly** for $s\equiv L\bmod N$. In fact $D^2$ is Frobenius on both coordinates, so $\Phi^N$ preserves both sets. The period of either set under $\Phi$ divides $N$ and cannot divide $L$, hence equals $N$.

At a composite there is also an average gap. Over odd multiples of $L$ through a complete period of $\Phi^L$, at most half of the pairs (initial second repeat, sampled time) land in the first repeat set. On a cycle of length $d$ containing $a$ first and $b$ second repeats the mean contribution is $ab/d\le(a+b)/4$ since $a+b\le d$ and odd multiples sample uniformly. Sum over cycles. This average is weaker than a pointwise half bound, which is not claimed.

## The rare event itself has full rank

Let $C_m=|{\cal C}|$ and $r=C_m/m$. We have **$r$ odd**, including on composite rungs. The [quadratic counting recurrence](fermat-trace-polynomial.md#how-many-seeds-have-a-repeat) gives
$$
 C_m=(2^m+1+K_m)/4,\quad
 C_{2m}=C_m(2^m+1-K_m)=2C_m(2^m+1-2C_m).
$$
The final parenthesis is odd and $C_1=1$, proving this assertion by iteration. All seeds have full Frobenius degree $m$ since a proper subfield would have even relative degree and trace zero.

For any starting pair $y$ let $a_j,b_j$ indicate respectively a first and a second repeat on the step from $\Phi^j y$. At a prime each has period $N$ and contains **exactly $r$ ones per period**. Indeed the pair states modulo simultaneous squaring are precisely the nonzero exponents modulo $\langle2\rangle$ by the [two-coordinate map](fermat-trace-pair.md#split-the-power-of-two-into-two-ordered-coordinates). There are $N$ of these, and tripling visits them once each. There are $r$ of either repeat type. Odd weight in a dyadic period gives full binary Hankel rank, since the period polynomial is a unit modulo $(Z+1)^N$. As $b_j=a_{j+L}$, we obtain
$$
\begin{array}{c|ccc}
 & \rho(a)&\rho(b)&\rho(a+b)\\\hline
 P\ \text{prime}&N&N&L\\
 P\ \text{composite}&<L&<L&<L
\end{array}
$$
where the composite row uses $R<L$. The sum in the prime row repeats a length-$L$ word of odd weight. This is a compulsory factor-two loss from forgetting the name of the repeating coordinate. The same indicator with names retained is as strong in rank as the [original signed-weight parity](fermat-rule90-tripling.md).

The sparsity quantifies why the required exchange is exceptional. At a prime at most $1+r(r-1)$ lags modulo $N$ can carry **any** second repeat to a first repeat. Their set is $L$ plus the difference set of the $r$ first-repeat positions. Thus their proportion is at most $(1+o(1))/(4m)$, using $C_m=Q/4+O(\sqrt Q)$. Nevertheless the distinguished lag $L$ always carries **all** second repeats on a prime rung. Sparsity alone cannot disqualify it.

## Additive relations between repeat positions

**PROVED.** There is a second kind of shift in this problem, addition to a root exponent. It has an exact overlap bound. Use \(q=Q^2\), and the cyclic group \(G=\mu_{q+1}\) in \(\mathbb F_{q^2}\). For \(z\in G\) put \(t(z)=z+z^{-1}\in\mathbb F_q\) and \(c(z)=t(z)+t(z)^Q\). In the [trace coordinates](fermat-trace-pair.md#a-compulsory-repeat-in-one-coordinate) reusing the set letters for their lifts, the lifted second-coordinate repeat set and first-coordinate repeat set are respectively
\[
 \mathcal B=\{z\in G:c(z)=1\},\qquad
 \mathcal A=\{z^{1+Q}:z\in\mathcal B\}.
\]
Indeed \(t(z)=1/x\) for the lift, and the second-coordinate repeat condition is relative trace one for \(1/x\). Raising to \(1+Q\) is the twisted swap. Both sets omit the identity and are invariant under inversion and squaring.

For \(g\ne1\) in \(G\) let \(J(g)\) count \(z\) with both \(z,gz\in\mathcal B\). Then
\[
 \begin{aligned}
    J(g)&\le4,\\
    J(g)&=3 &&(g\in\mathcal B),\\
    J(g)&=2+2\operatorname{Tr}_m(1/(1+c(g))) &&(g\in\mathcal A).
 \end{aligned}
\]
For \(g\in\mathcal B\) the three solutions are exactly \(g,g^{-2},g^{-1/2}\), using the unique square root in \(G\). Thus on writing elements as powers of a fixed primitive root, every additive triple \(a,b,a+b\) in the second-repeat exponents lies in **one signed doubling orbit**. The same holds for the first-repeat exponents by the invertible multiplier \(1+Q\).

**Proof.** Put \(t=t(z),s=t(gz),r=t(g)\). The two trace conditions imply \(W=t+s\in\mathbb F_Q\). Direct multiplication gives \(t^2+s^2+rts=r^2\). Consequently
\[
      t^2+Wt=r+W^2/r,\qquad
      1+W=r+r^Q+W^2(1/r+1/r^Q).
\]
The second equation has at most two solutions for \(W\), and the first at most two for \(t\). Each pair determines \(z=(s+g^{-1}t)/r\) uniquely. Conversely a solution with \(t+t^Q=1\) really gives a point in \(G\). The product of this formula for \(z\) with its \(q\)-th power is one by the identity above, and substitution recovers \(t,s\).

For \(g\in\mathcal B\) the three displayed solutions work by inversion and squaring and are distinct since \(3\nmid |G|\). The involution \(z\mapsto(gz)^{-1}\) on the solutions has exactly one fixed point, \(g^{-1/2}\). Hence the upper bound forces three.

For \(g\in\mathcal A\), \(r^{Q+1}=1\) and \(c=c(g)\) satisfies \(\operatorname{Tr}_m c=\operatorname{Tr}_m(1/c)=1\) by the first-coordinate norm criterion. In particular \(c\ne0,1\), and \(r^2=cr+1\). The two possible \(W\)'s are \(1,1+1/c\). At \(W=1\) the equation \(t^2+t=c\) has two solutions of relative trace one since \(\operatorname{Tr}_m c=1\). At \(W=1+1/c\) write \(t=r/c+d\), so the trace condition means exactly \(d\in\mathbb F_Q\). Substitution gives
\[
               (d/W)^2+d/W=c+1/(c+1)^2 .
\]
There are two solutions precisely when \(\operatorname{Tr}_m(1/(c+1))=1\), and zero otherwise.

As a consequence the XOR of \(j\) distinct additive translates of the second-repeat indicator has support at least \(j(|\mathcal B|-4(j-1))\) by retaining sites covered exactly once. This lower bound concerns addition to the exponent. The time action multiplies it by three.

**FINITE-EXACT.** Run `python3 -B 04-computation/experiments/fermat_repeat_overlap.py`. The [checker](../04-computation/experiments/fermat_repeat_overlap.py) tests every nonidentity shift for \(n=3,4\). The counts at overlap sizes \(0,1,2,3,4\) are \((160,0,64,16,16)\) and \((35776,0,18048,288,11424)\) respectively. Among the 288 first-repeat shifts for \(n=4\), exactly 96 give two and 192 give four.

## Which two-term multipliers can carry a repeat?

**PROVED.** Suppose \(w(\eta)=2\) for the [minimum signed weight](fermat-rule90-tripling.md) modulo \(P\). On the lifted repeat sets apply \(z\mapsto z^\eta\).

* No element of either repeat set maps into that same set. In particular **every** time lag \(j\) with \(w(3^j)=2\) forbids a same-coordinate repeat at the two ends of that lag, even on a proper denominator.
* The multipliers in \((1+Q)\langle2\rangle\) exchange the two repeat sets. All other weight-two multipliers miss every first-coordinate target \(g\) with \(\operatorname{Tr}_m(1/(1+c(g)))=0\) when starting on the second-coordinate set. Such targets exist at every size here.

Indeed write \(\eta=2^i+2^j\) modulo \(P\), absorbing signs since \(2^k=-1\). For \(z\in\mathcal B\), set \(U=z^{2^i},V=z^{2^j}\), so \(g=UV\). Any equality between powers of two in their exponents modulo the order of \(z\) holds modulo \(P\) as well. This follows because two has order exactly \(2k\) modulo **every** divisor of \(P\) greater than one.

If \(g\in\mathcal B\), the three overlap solutions at \(g\), applied to \(U^{-1},gU^{-1}=V\), force \(U=V\), \(V=U^{-2}\) or \(U=V^{-2}\). In each case the sum \(2^i+2^j\) reduces to a single signed power of two modulo \(P\), impossible. The same argument for \(\mathcal A\) follows by the invertible multiplier \(1+Q\).

If \(g\in\mathcal A\), there are already two distinct ordered decompositions as \(g=y\,y^Q\) in either order with \(y\in\mathcal B\). When the overlap is two these exhaust all possibilities. Hence \(V=U^Q\) or \(U=V^Q\), forcing \(\eta\in(1+Q)\langle2\rangle\). Conversely those multipliers exchange the two sets since \((1+Q)^2\equiv 2Q\bmod P\).

For existence, write \(m=2s\), \(R=2^s\) and \(\lambda_j(v)=\sum_{i=0}^{j/2-1}v^{4^i}\) for the relative trace to \(\mathbb F_4\) in even degree \(j\). We need a \(c\in\mathcal C\) with \(\operatorname{Tr}_m(1/(1+c))=0\). This is equivalent to finding \(d\) with
\[
                 \lambda_m(d)=1,\qquad \operatorname{Tr}_m(1/d)=1.
\]
Indeed the two roots of \(c^2+c=d\) lie in \(\mathbb F_Q\), since \(\operatorname{Tr}_m d=0\). Both have trace one by \(\lambda_m(c^2+c)=\operatorname{Tr}_m c\). The traces of their reciprocals are opposite since the reciprocals sum to \(1/d\). Choose the root with reciprocal trace one. Conversely each desired \(c\) gives such a \(d\), and \(c\) is a valid first-repeat parameter by the pair parametrization.

Choose any \(a\in\mathbb F_R\) with \(\lambda_s(a)=1\), possible since \(s\ge2\) is even and the trace is onto. Pick \(b\in\mathbb F_R^\times\) with \(\operatorname{Tr}_s b=\operatorname{Tr}_s(1/(ab))=1\). Both requirements specify sets of size \(R/2\) among \(R-1\) nonzero elements. A root \(d\) of \(X^2+aX+a^2 b\) lies outside \(\mathbb F_R\) by the trace of \(b\). Its relative trace is \(a\), its norm is \(a^2 b\), and its inverse has relative trace \(1/(ab)\). Trace transitivity proves both requirements on \(d\).

In fact the number of missed parameters specified this way is \(Q/8+O(Q^{3/4})\). To count them take all \(R/4\) choices of \(a\) and \(R/2\) choices of trace-one \(b\) above. Each pair passing the last trace test yields two \(d\)'s, with the pair recovered from their trace and norm. The error from counting half the pairs comes from summing \((-1)^{\operatorname{Tr}_s(xy)}\) over the reciprocal sets \(x=1/a,y=1/b\). By Cauchy–Schwarz and orthogonality its magnitude is at most \(\sqrt{R(R/4)(R/2)}\).

## One small exceptional set for every nonstandard pair of powers

**PROVED.** Of the \(C_m\) second-repeat parameters \(c\), at most
\[
                          6\sqrt Q-12
\]
can be carried to a first repeat by **any choice** of a weight-two multiplier outside \((1+Q)\langle2\rangle\). The multiplier may depend on the seed. The obstruction is uniform in both signs and all bit positions.

Remove the outer doubling and write the two candidates as \(1\pm2^l\) for \(1\le l<k\), \(l\ne m\). Put \(h=\operatorname{dist}(l,m\mathbb Z)\). Neither sign can work if \(h\le n-3\) or \(h=m/2\).

To see this take \(z\in\mathcal B\), write \(t=z+z^{-1}\), \(c=t(t+1)\in\mathcal C\), and put
\[
       v=t^{2^l},\quad W=t+v,\quad T=1+W,\quad a=tv.
\]
Here \(t^Q=t+1\), so \(W,T\in\mathbb F_Q\), \(a+a^Q=T\), and \(a^{Q+1}=c^{1+2^l}\). Neither \(W\) nor \(T\) vanishes, since \(t\) has full degree \(k\) and \(l\ne0,m\).

For the two candidates \(g=z^{1\pm2^l}\), the two values \(r=g+1/g\) are precisely the roots of
\[
                      r^2+a r+W^2=0.
\]
A first-repeat hit requires \(r^{Q+1}=1\). Taking the conjugate, multiplying by \(r^2\) and adding gives \(r+1/r=1/T\). Thus \((a+1/T)r=T^2\). Taking norms gives
\[
             T^6+(1+c^{1+2^l})T^2+1=0 .                       \tag{*}
\]
Conversely (*) gives \((a+1/T)^{Q+1}=T^4\), so \(r=T^2/(a+1/T)\) has norm one and relative trace \(1/T\). Substitution shows it is a root of the quadratic. Hence (*) is necessary and sufficient for **one** of the two signs to work, and determines a unique successful root.

Now \(W=\sum_{i=0}^{l-1}c^{2^i}\). Reduce \(l\) modulo \(m\), adding the appropriate trace bit since \(\operatorname{Tr}_m c=1\). If the remainder exceeds \(m/2\), raise (*) to the \(2^h\)-th power. This changes \(c^{1+2^l}\) to \(c^{1+2^h}\), and the transformed partial sum is its complementary sum up to one. Thus for each \(h\) only two polynomials in \(c\) can occur, obtained from (*) by replacing \(l\) by \(h\) and \(T\) by
\[
                        e+\sum_{i=0}^{h-1} c^{2^i},\qquad e=0,1.
\]
Each has degree exactly \(3\cdot2^h\), from the sixth power. Every \(c\) has degree \(m\), excluding \(h\le n-3\). At \(h=m/2\), \(T^{2^h}=T+1\) and \(c^{1+2^h}\) is fixed by this conjugation. Adding the two equations forces \(c^{1+2^h}=T^4+T^2\). Substitution gives \(T^4+T^2+1=0\), so \(T\in\mathbb F_4\), contradicting \(T^{2^h}=T+1\) since \(h\) is even. Summing the degree bounds for \(1\le h<m/2\) gives the claimed exceptional set bound.

**FINITE-EXACT.** The [overlap checker](../04-computation/experiments/fermat_repeat_overlap.py) also tries both signs at every nonstandard gap and every lifted second-repeat input for \(n=3,4\), comparing (*) to actual hits. The union contains zero of four seeds for \(n=3\) and eight of 72 seeds for \(n=4\). These exclusions do not disqualify the specific standard pair required by primality.

## A uniform obstruction for sparse multipliers

**PROVED.** At \(n\ge4\), any multiplier that sends every second repeat to a first repeat is either in \((1+Q)\langle2\rangle\) or has minimum signed weight at least \(\lceil k/6\rceil\). The corresponding statement for preserving the second repeat set uses \(\langle2\rangle\) instead. A nonstandard multiplier working on the whole set must meet **every cyclic three-site window** when its signed nonadjacent support is projected modulo \(m\).

There is a uniform estimate even if the multiplier can depend on the seed. For \(n\ge33\), the fraction of second-repeat parameters permitting **any** nonstandard return to either repeat set by a multiplier of signed weight at most 10,000 is less than \(2^{-89490}\). Here nonstandard means outside the specified class for the destination.

### A short exponent on the trace curve

Write a multiplier as \(b+cQ\bmod P\) with signed integers \(b,c\). Put \(X=z,Y=z^Q\) on the second-repeat set \(\mathcal B\), so
\[
 X+X^{-1}+Y+Y^{-1}=1 .
\]
Define
\[
 H_{b,c}=X^bY^c+X^{-b}Y^{-c}+Y^bX^{-c}+Y^{-b}X^c .
\]
To reach \(\mathcal B\) we need \(H_{b,c}=1\). To reach \(\mathcal A\) the relative norm of \(X^bY^c+X^{-b}Y^{-c}\) must equal one, giving \(H_{b-c,b+c}=1\).

For any integers \(u,v\) both nonzero, the equation \(H_{u,v}=1\) selects at most \(|u|+|v|\) **parameters** on the seed set. To see this, take the product of \(1+H_{u,v}\) at \(Y\) and \(Y^{-1}\). The result is symmetric in \(Y,Y^{-1}\), and each \(Y^j+Y^{-j}\) is a polynomial of degree \(|j|\) in \(1+X+X^{-1}\) by the usual two-term recursion. Each Laurent monomial of the product had sum of absolute exponents at most \(2(|u|+|v|)\), so the final exponents of \(X\) lie in the interval with endpoints \(\pm2(|u|+|v|)\).

This Laurent polynomial is nonzero. On the formal branch with \(Y\) leading in \(X\), the four exponents at infinity of \(H_{u,v}\) are \(\pm(u+v),\pm(u-v)\). The positive maximum \(|u|+|v|\) is unique. The reciprocal branch gives the same conclusion. Explicitly, for \(W=1+X+X^{-1}\) the branch
\[
                  Y=W\left(1+\sum_{j\ge1}W^{-2^j}\right)
\]
solves \(Y^2+WY+1=0\) by squaring. Thus there are at most \(4(|u|+|v|)\) possible \(X\)'s. Every successful parameter has four distinct lifts \(X,X^{-1},X^Q,X^{-Q}\), all successful, proving the parameter bound.

When exactly one exponent is nonzero write its magnitude as \(2^r a\) with \(a\) odd. In terms of \(T=X+X^{-1}\) the equation becomes
\[
                   (D_a(T)+D_a(T+1))^{2^r}=1,
\]
where \(D_a(X+X^{-1})=X^a+X^{-a}\). The polynomial \(D_a\) is monic of degree \(a\) by the same recursion. For \(a>1\) odd the sum has degree \(a-1\), so the same bound applies. At \(a=1\) the equation is automatic, exactly the standard type. Both exponents zero give no hit. In particular for a nonstandard multiplier the bounds to the two destinations are respectively
\[
                |b|+|c|,\qquad |b-c|+|b+c|=2\max(|b|,|c|).
\]

### The largest circular gap

Take a cyclically nonadjacent signed word of minimum weight \(w>0\) by [the signed formula](fermat-rule90-tripling.md#1-a-weight-formula-for-every-nonzero-residue). Project its occupied positions modulo \(m\), ignoring signs but retaining the presence of a site even when both lifts are occupied. Let \(d\) be the largest cyclic distance between consecutive occupied positions, taking \(d=m\) for a single site. Then \(d\ge m/w\). Multiplication by a power of two preserves both destinations, so rotate the occupied positions into \([0,m-d]\) modulo \(m\). The two lanes of the actual signed word now supply \(b,c\) with
\[
              \max(|b|,|c|)<(4/3)2^{m-d}
\]
by summing every other bit position in each lane. The number of successful parameters at either nonstandard destination is at most \((8/3)Q2^{-d}\). For \(d\ge4\) this is at most \(Q/6\), below \(C_m\) by [the seed count](fermat-trace-polynomial.md#how-many-seeds-have-a-repeat) when \(m\ge8\). This proves the window claim.

Finally there are fewer than \(2(2k)^h\) signed words of positive weight at most \(h\), even if we order the summands. Using \(C_m\ge Q/5\) at \(m\ge8\) and summing over the two possible destinations, the exceptional fraction is at most
\[
               (160/3)\,2^{h(n+1)-m/h}.
\]
At \(h=10{,}000\) the exponent is less than \(-89{,}496\) at \(n=33\) and decreases thereafter, proving the uniform bound. The estimate still permits the **standard** multiplier that would realize the prime half-period. Ruling out that particular iterate is open.

**FINITE-EXACT.** Run `python3 -B 04-computation/experiments/fermat_repeat_support.py`. The [checker](../04-computation/experiments/fermat_repeat_support.py) tries all 256 and 65,536 nonzero multipliers at \(F_3,F_4\) respectively, both destinations, all four and 72 seed parameters and the rotated signed words. Exactly 16 and 32 multipliers, respectively, hit all parameters per destination, precisely the standard ones. The largest parameter counts among nonstandard multipliers for either destination are zero and 16, respectively.

## Exact experiments

Run `python3 -B 04-computation/experiments/fermat_repeat_rank.py`. The [checker](../04-computation/experiments/fermat_repeat_rank.py) uses every Frobenius class of second repeats and every dyadic lag from 1 through $L$. Entries count classes whose first coordinate repeats after the indicated lag.

| Fermat index | Classes | Positive counts among dyadic lags | Classes hitting at $L$ |
|---:|---:|---|---:|
| 3 | 1 | one at 8 | 1 |
| 4 | 9 | one at 2 and nine at 1,024 | 9 |
| 5 | 1,017 | none in 26 tests | 0 |

**FINITE-EXACT.** For the first two rows the named and unnamed ranks are respectively $(16,8)$ and $(2048,1024)$ by direct elimination. The numbers of lags permitting any transfer at all are 1 and 71. For the finite jumps the checker works in the quadratic algebra $T^2+T=c$ with Dickson polynomials $D_e(z+1/z)=z^e+z^{-e}$. Compute $e=3^s\bmod P$, then double adjacent indices using $D_{2j}=D_j^2$, $D_{2j+1}=D_jD_{j+1}+T$. The resulting norm is $V_s$. The first two rows also compare this procedure with the simultaneous recurrence over a whole period. The third row makes no assumption about beyond-prefix rank from the absence of hits.
