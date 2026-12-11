# Biased parity reveals finite Nim classes and a sharp first-moment transition

Choose the bits $w_i$ of the accelerated Collatz parity itinerary independently with $\Pr(w_i=1)=p$, $0<p<1$, and set $x=Q^{-1}(w)$. Write $J_h(x)$ for the number of finite raw edits with parity edit of length at most $h$, including zero, and $J_\infty=\lim_hJ_h$. Put $c=\log_2 3$, $\alpha=1/c$ and $H(p)=-p\log_2p-(1-p)\log_2(1-p)$. This changes the address measure. The accelerated map and the definition of a legal finite edit remain the same. [Haar class counts](EDIT-CLASS-SIZE.md)

**PROVED.**

* If $p>\alpha=0.63092975\ldots$, the entire class is finite almost surely. Its size nonetheless has unbounded support for every $p<1$ in this range.
* If $0<p<p_0=0.60908977\ldots$, where $H(p_0)=c p_0$, then $\liminf_h h^{-1}\log_2 J_h\ge H(p)-cp>0$ almost surely. At $p=\alpha$ the growth is subexponential almost surely.
* For every $0<p<1$, $\mathbb E_p J_\infty<\infty$ **if and only if** $p>3/4$. At $p=3/4$, for all sufficiently large $h$,
$$
              C\sqrt h\le \mathbb E_{3/4} J_h\le 1+h/2 .
$$
Thus every $\alpha<p\le3/4$ gives an almost surely finite class of infinite mean. For each fixed $p$ the finite-class event has probability zero or one. Its value at biases in $[p_0,\alpha]$ and the exact growth order at $3/4$ remain open.
* If $\mathcal F=\{x:J_\infty(x)<\infty\}$ in the raw 2-adic metric, then
$$
       0.94995552\ldots=H(\alpha)\le\dim_H\mathcal F
                \le H(p_0)=0.96538444\ldots .
$$
Within the stratum of limiting parity frequency $p>\alpha$ the finite-class set has exactly dimension $H(p)$.

## The real offset bounds the rank inside a class

At width $h$ the word $w$ has count $g$, canonical raw prefix $a$, endpoint $t$ and scaled nonnegative offset
$$
   u_h(w)=\sum_{0\le i<h:w_i=1}\frac{2^i}{3^{g_{i+1}}},\qquad
   g_j=\sum_{i<j}w_i,\qquad
   a=2^h t/3^g-u_h(w),\quad 0\le t<3^g .
$$
Off a countable exceptional set of addresses, the class is exactly the set of low prefixes sharing $(g,t)$, as in the Haar proof: unequal slopes at a finite edit allow at most one remaining raw tail on each cylinder fixing its changed bits. The biased law has no atoms, so this exceptional set is null for all $0<p<1$. For every address, even exceptional ones, every low prefix in its $(g,t)$ bucket supplies a legal edit.

Conditional on a bucket the source is uniform for every $p$, since all its words have probability $p^g(1-p)^{h-g}$. Let $U_h$ count the admissible upward moves including the source. Any move from $a$ to a greater $a'$ in this bucket has $a'-a=u_h(w)-u_h(w')\le u_h(w)$. Hence $U_h\le1+u_h(w)$ and conditionally on $J_h=n$ it is uniform on $1,\ldots,n$. If $p>\alpha$, $g_i/i\to p$ gives $u_\infty=\lim_h u_h<\infty$ almost surely by exponential decay of the summands. For each $M$, the chance of $J_h\ge M$ is at most $\Pr(1+u_\infty\ge\sqrt M)+M^{-1/2}$ by uniform rank. Since $J_h$ increases this proves almost-sure finiteness. Arbitrarily large finite buckets exist by the Haar growth theorem. Each such finite prefix has positive probability for all $0<p<1$, proving unbounded support.

For all $p$ the rank bound and Borel–Cantelli give $J_h\le h^2 U_h$ eventually almost surely. Also
$$
    \log_2(1+u_h)\le O(\log(h+2))+\max_{0\le i\le h}(i-cg_i).
$$
The strong law therefore gives the upper growth rate $\limsup_h h^{-1}\log_2 J_h\le\max(0,1-cp)$, including the critical subexponential result. At $p=\alpha$ the iterated-logarithm upper bound is $\limsup_h\log_2J_h/\sqrt{2h\log\log h}\le c\sqrt{p(1-p)}$. In the other direction, conditionally at weight $g$ the total number of words is $\binom hg$ and at most $3^g$ endpoints occur. Thus the probability of lying in a bucket smaller than $\binom hg/(h^2 3^g)$ is at most $h^{-2}$. Borel–Cantelli, Stirling and $g/h\to p$ give the stated lower rate. Strict concavity of $H(p)-cp$ yields the unique positive zero $p_0$.

## The Bernoulli bias cannot produce a mixture of finite and infinite classes

**PROVED.** For each fixed $0<p<1$, $\Pr_p(J_\infty<\infty)\in\{0,1\}$. This is a zero–one statement at each bias. The proof does not require monotonicity in $p$.

On the conull set with the bucket description, the edit relation is the increasing union of its finite-width relations, given by countably many partial swaps of equal-$(g,t)$ prefixes with unchanged high tail. Each swap preserves the Bernoulli-$p$ measure, since the prefixes have equal weight and length. Consequently for every nonnegative measurable transport on ordered pairs in this relation, the integrals of the amounts sent and received agree. This follows already on each finite-width relation by conditional uniformity within each bucket, then on the full relation by monotone convergence.

Each class divides into at most three sub-classes according to the ordinary integer displacement of raw addresses modulo three, measured relative to any chosen member. Almost every point of an infinite class lies in an infinite sub-class. In fact in each infinite class let $A$ be the union of its finite sub-classes, a finite set since there are at most three. In classes with $A$ nonempty, send one unit from each vertex uniformly among $A$. Each vertex in $A$ receives infinite total while the sent mass is at most one per vertex. Equality of the integrals forces the set of such receiving vertices to have measure zero. The same proof applies to any fixed integer modulus.

Now let $w'$ be the parity tail obtained by deleting the first bit $l$, and write $x'=Q^{-1}(w')$. Prepending $l$ recovers the raw address $(2x'-l)/3^l$. A tail edit with raw displacement $n$ thus gives displacement $2n/3^l$ after prepending. For $l=0$ every such edit lifts, and for $l=1$ all edits in the source sub-class modulo three lift. An ordinary integer difference corresponds to finite raw XOR for these noninteger addresses: adding a fixed integer changes only finitely many bits unless the address has an eventually constant binary tail. The countable integer exceptions have zero biased measure. The parity difference of the lifted pair is finite as well. Thus if the shift of $w$ has an infinite class, $w$ almost surely has an infinite class. The shift preserves the Bernoulli measure, so inclusion must be equality modulo null sets. Ergodicity of the Bernoulli shift proves the assertion.

## The threshold for finite expectation, including its boundary

Let $N_{g,t}$ denote the number of words in the bucket. Cauchy–Schwarz at each weight, then over weights, gives
$$
 \mathbb E_p J_h
 =\sum_g p^g(1-p)^{h-g}\sum_t N_{g,t}^2
 \ge \sum_g \binom hg^2(p/3)^g(1-p)^{h-g}
 \ge\frac{(\sqrt{1-p}+\sqrt{p/3})^{2h}}{h+1}.
$$
The base is greater than one precisely for $0<p<3/4$. For the upper bound uniform rank gives $\mathbb E_p J_h=2\mathbb E_p U_h-1\le1+2\mathbb E_p u_h$. Independence of the bits yields
$$
        \mathbb E_p u_h=\frac p3\sum_{i=0}^{h-1}
                         [2(1-p+p/3)]^i .
$$
This stays bounded if $p>3/4$, and is $h/4$ at equality. More generally if $\theta>0$ and $2^\theta(1-p+p3^{-\theta})<1$, then $\mathbb E_p J_\infty^\theta<\infty$. The offset series has bounded $\theta$-moment by subadditivity for $\theta\le1$ and Minkowski for $\theta\ge1$. Moreover averaging $r^\theta$ over $1\le r\le J_h$ gives at least $J_h^\theta/(1+\theta)$.

At $p=3/4$ changing measure back to fair words has density exactly $3^g/2^h=1/R_g$ at width $h$. On a central range $|g-h/2|\le\sqrt h$, Stirling gives $\binom hg\ge c_1 2^h/\sqrt h$, and that central range has Haar probability bounded away from zero. Conditional on any such $g$, bucket counting gives chance at least $1/2$ of $J_h\ge \binom hg/(2\,3^g)$. Consequently $J_h/R_g\ge c_2/\sqrt h$ on a Haar event of probability bounded away from zero uniformly in large $h$.

For sufficiently large fixed $A$ and $j=\lceil A\log(h+2)\rceil$, the Haar theorem gives $J_{h-j}/J_h\to0$ in probability. Indeed the ratio of the two $R$'s is $2^{-j}3^{g_h-g_{h-j}}$, exponentially small in $j$ on a typical terminal block; the explicit polynomial class bounds from that theorem are absorbed by choosing $A$ large. Intersecting with the preceding central event and changing measure proves
$$
       \mathbb E_{3/4}(J_h-J_{h-j})
            =\mathbb E_{1/2}\frac{J_h-J_{h-j}}{R_g}\ge c_3/\sqrt h .
$$
For $h$ between $N/2$ and $N$, choose endpoints spaced $1+\lceil A\log(N+2)\rceil$ apart. Their addition windows are disjoint and class sizes increase. Summing $\gg N/\log N$ lower bounds proves $\mathbb E_{3/4}J_N\gg\sqrt N/\log N$. This proves the critical divergence without inferring it from an estimate at nearby tilts. [Localization of incoming moves near the final width](EDIT-CLASS-SIZE.md)

## Stopping at the likelihood threshold improves the critical bound

**PROVED.** At $p=3/4$, for all sufficiently large $z$,
$$
      \frac{c_4}{z\sqrt{\log z}}\le \Pr_{3/4}(J_\infty\ge z)
                \le \frac{C_4}{z}.
$$
The lower bound already holds for $J_N$ whenever $N\ge C_5\log z$. In particular integrating up to $z=\exp(N/C_5)$ gives the stronger $\mathbb E_{3/4}J_N\gg\sqrt N$ recorded above. These inequalities give the full logarithmic tail exponent $\lim_{z\to\infty}\log\Pr(J_\infty\ge z)/\log z=-1$ while leaving a square root of a logarithm between the tail bounds.

For the lower bound let $B=A z\sqrt{\log z}$, with $A$ a sufficiently large fixed constant. Under fair words $\log_2 R_h$ is a walk with bounded increments and positive mean increment $\gamma$. Its first hitting time $T_B$ of $[\log_2 B,\infty)$ lies in a deterministic interval of $O(\sqrt{\log B})$ consecutive widths centered at $(\log_2 B)/\gamma$ with probability at least $3/4$. Indeed Kolmogorov's maximal variance inequality for the centered walk excludes an early crossing and the ordinary variance bound excludes a late one, with failure $O(1/D^2)$ when the interval has half-width $D\sqrt{\log B}$. At its crossing $B\le R_h<2B$ since one increment multiplies $R$ by at most two. At each candidate width this interval for $R_h$ contains at most one possible weight $g$, since the weight step has factor three. At that weight, at most $z3^g$ words belong to buckets of size smaller than $z$. Their **unconditional** Haar probability is therefore at most $z/B$. Summation over the candidate widths costs $O(\sqrt{\log B}\,z/B)$, which is below $1/4$ for large $A$. Consequently $J_{T_B}\ge z$ with Haar probability at least $1/2$ on the stated width interval. At the stopping time the critical likelihood relative to Haar is $1/R_{T_B}\ge1/(2B)$, by applying the finite-width identity separately on the disjoint hitting events. This gives the lower bound by width $C_5\log z$.

For the upper bound use the real perpetuity. At the critical bias $u_\infty$ solves $U= A_0 U'+B_0$ in law, with $U'$ independent and $(A_0,B_0)$ equal to $(2,0)$ or $(2/3,1/3)$ with probabilities $1/4,3/4$. Goldie's implicit renewal theorem gives
$$
         \Pr(U>z)\sim \frac{1}{4\log(2/\sqrt3)}\,z^{-1}.
$$
Indeed $\mathbb E\log A_0<0$, $\mathbb E A_0=1$, $\mathbb E[A_0\log A_0]=\log(2/\sqrt3)>0$, and the exponent-one renewal numerator is $\mathbb E B_0=1/4$. The generators have no common fixed real point. To meet even the nonlattice convention forbidding a translated lattice, group independent blocks of length one or two with equal probabilities. The block log-multiplier support then has differences $\log2$ and $\log3$, whose ratio is irrational, and both the exponent-one numerator and denominator are multiplied by mean block length. All required moments are finite. From uniform rank, for each $h$, $\Pr(J_h\ge 2z)\le 2\Pr(U_h\ge z)\le 2\Pr(1+u_\infty\ge z)$. Let $h\to\infty$ to transfer the upper bound to the edit class. The perpetuity tail coefficient is a consequence of the cited renewal theorem; the class-size lower bound uses the discrete likelihood stopping argument. [Goldie, Theorem 4.1, *Implicit Renewal Theory and Tails of Solutions of Random Equations*](https://doi.org/10.1214/aoap/1177005985) · [Kevei, hypotheses for the Kesten–Grincevičius–Goldie theorem](https://arxiv.org/abs/1512.07262)

## The Hausdorff size of the finite-class locus

For a fixed bound $M$, every prefix of an address with $J_\infty\le M$ lives in a bucket of size at most $M$. At weight $g$ this gives at most $\min(\binom hg,M3^g)$ prefixes. Covering by the length-$h$ cylinders, summing over $g$ and taking the countable union over $M$ proves
$$
    \dim_H\mathcal F\le \sup_{0\le v\le1}\min(H(v),cv)=H(p_0).
$$
Here strict increase of $cv$ and the decrease of $H(v)$ above $1/2$ locate the maximum. For the lower bound the parity code permutes each level of dyadic cylinders and is an isometry of $\mathbb Z_2$. A $p$-typical raw cylinder has mass $p^{g_h}(1-p)^{h-g_h}=2^{-hH(p)+o(h)}$. By the mass distribution bound any set of full biased mass has Hausdorff dimension at least $H(p)$; restrict first to a positive-mass set carrying the corresponding uniform eventual cylinder upper bound. The frequency-$p$ stratum has dimension at most $H(p)$ by binomial counting. For every $p>\alpha$, almost-sure finiteness realizes that full dimension, and sending $p\downarrow\alpha$ gives the global lower bound.
