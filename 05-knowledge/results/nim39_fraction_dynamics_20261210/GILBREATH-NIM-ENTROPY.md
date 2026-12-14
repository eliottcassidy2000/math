# A subexponential bound for sparse Gilbreath peaks

**Stronger bound.** The [three-coordinate switch encoding](GILBREATH-SWITCH-CHAINS.md) and [ordered-prefix entropy bound](GILBREATH-PREFIX-ENTROPY.md) improve the logarithm of the factor below to $O(s d^{0.883})$. The dyadic charging inequality, exact divisor reduction and phase restrictions below apply independently.

**PROVED for arbitrary finite tapes.** The binary Sierpiński pattern of a single high entry tolerates subexponential contrast. More generally suppose every width-$(d+1)$ subword has at most $s$ marked entries. On a tape of length at least $d+1$, assume
$$
 0\le g_i\le H,\qquad |g_i-Hb_i|\le M,\qquad b_i\in\{0,1\}
$$
with $b_i=1$ on the marks. Write $D$ for adjacent absolute differences, $\Delta=1+S$ for adjacent XOR on bits. For every $0\le t\le d$ and every supported position,
$$
 |(D^t g)_i-H(\Delta^t b)_i|\le M F_s(d).
 \tag{1}
$$
One can take $F_0=1$ and, uniformly for $1\le s=o(\log d)$,
$$
 \log F_s(d)\ll \frac{ds}{\log d}\log\left(\frac{e\log d}{s}\right)=o(d).
 \tag{2}
$$
In particular for one spike, $H>2M\exp(Cd\log\log d/\log d)$ suffices at large $d$ to identify **every** height above $H/2$ through time $d$ by Lucas addresses. This improves the exponential sufficient contrast from the [sixteen-step envelope](../../../research/gilbreath_four_step_spike_pascal_shadow_20261214.md). It does not establish polynomial growth. Dense marks can also be handled if their transition word is sparse, by first applying one difference and replacing $M$ by $2M$.

## 1. Turn comparisons into path counts

Use a fixed target and its circuit of parents. An error at a cell with predicted bit zero is at most the **maximum** parent error. Both predictions agree, and actual heights remain between 0 and $H$, so the parent deviations have the same weak sign. At a predicted one, add the two errors by the triangle inequality. Start all upper bounds at one, and apply these max and sum operations following the binary prediction. The final integer counts backward paths. At a max node retain just one maximizing arc, fixing ties once, and at a sum node retain both. Paths that merge are still counted with multiplicity.

A predicted one at time $t$ has at least one contributing marked input $a$. Give the node the least such mark as its color. At column $i$ its coordinates relative to $a$ satisfy
$$
 x=a-i,\quad y=t-x,\quad x,y\ge0,\qquad x\mathbin{\&}y=0.
$$
In chronological order on a path, each step increases either $x$ or $y$ by one, including outside that color's support. This is the carry-free Nim condition from [the circular cut](GAUSS-CARRY-STAIRCASE.md). The new ingredient is how much time a mixed sequence of directions must miss **inside** this set. No independence or random orientations are assumed.

## 2. The cost of visiting both halves

Let $n$ be the least power of two strictly greater than $d$, and partition $[0,n)$ into dyadic blocks of $b=n/2^k$ time slots. Unused times are empty. Fix a path and **one** color. Mark just the times $t>0$ where the visited node has this color. At each mark record the direction of the step entering it. For each nonempty bottom block $J$ let $m_J$ count the minority direction among its marked steps.

Build the binary tree of occupied time blocks down to these bottom blocks, suppressing all nodes with only one occupied child. Label the earlier child at a fork by 1 and the later by 0. Write $w_J$ for the popcount of the resulting address. Then
$$
                        \sum_J w_J m_J\le n . \tag{3}
$$

To see the geometry, consider an aligned interval $[a,a+2q)$ at a fork. At every marked time in it the two coordinates divided by $2q$ and rounded down have sum $a/(2q)$, since there is no carry. Both quotients are nondecreasing, so they are individually fixed. Subtract the common corner. In the first half the local coordinates are below $q$. At the **first** mark of the second half exactly one has acquired the $q$ bit, say $x$. If that time is $a+q+u$, the other coordinate $y$ is at most $u$. Through the last first-half mark $y$ was at most that large, too. Thus the number of first-half marked steps increasing $y$ is at most $u+1$, allowing the first step to enter across the corner. This pays all the $m_J$ in the earlier child at once. Exchange $x,y$ if needed.

Charge the $u+1$ times from the midpoint through the first second-half mark inclusive. The charged intervals at different forks are disjoint. A descendant in the second child can only start charging strictly after that child's first mark because it too needs an earlier mark. Earlier descendants and disjoint branches are separated by time. Summation gives (3). Equivalently the previously unused time before resuming a color pays for every earlier-child bit of the compressed address.

## 3. Compress the choices, including all merged paths

For any $1\le h\le k$, the total minority count of one color is at most
$$
 U=\left\lfloor n/h\right\rfloor + b\sum_{j<h}\binom{k}{j}.
$$
Indeed use (3) for addresses of weight at least $h$. The remaining leaf addresses are prefix-free and of length at most $k$. Padding by zeros injects them into the low-weight words of length $k$.

Store one majority direction for every bottom block and every color, with arbitrary fixed defaults for empty blocks or ties. Store also the set of times when the actual step disagrees with the indicated majority at a branching node. There is at most one visited node per time. From the fixed target decode backwards, using the fixed arc at each max node and the majority with its exception flag at each sum node. This reconstructs a unique path even though its color sequence was never stored. Hence a valid finite bound is
$$
 F_s(d)=\min\left(2^d,
    \min_{1\le h\le k\le\log_2 n}
      2^{s2^k}\sum_{j=0}^{\min(n,sU)}\binom{n}{j}\right), \tag{4}
$$
with the trivial bound when no parameters are available. For (2) take $b$ a power of two comparable to $\log n$, $k=\log_2(n/b)$ and $h=\lfloor k/4\rfloor$. The low-weight proportion is exponentially small in $k$ by the binomial expansion at $1/3$. Thus $U=O(n/\log n)$. The standard estimate $\sum_{j\le a}\binom nj\le(en/a)^a$ for $1\le a\le n/2$ finishes the proof.

The [checker](gilbreath_nim_entropy.py) uses a looser $2n/h$ in its optional finite formula. At practical depths the exact max/sum recursion can be far smaller than (4). For example the largest one-spike path count on the full cone's row 1024 has 287 binary digits. This counts paths in the majorant, with no claim of simultaneous attainment of the errors.

## 4. Consequence for a divisible cut, with arbitrary sizes of isolated peaks

**PROVED.** Let $g$ be nonnegative integers. Call a site large if $g_i>B$ and suppose large sites are separated by more than $d$ indices. Let $m>B F_1(d)$ divide the whole row-$d$ cut, $d\ge1$. Write $g_i=mq_i+r_i$ with $0\le r_i<m$. Then
$$
 \boxed{\quad (D^d g)_j=m\sum_{u\subseteq d}q_{j+u},
       \qquad \Delta^d(r\bmod2)=0 .\quad} \tag{5}
$$
The sum is ordinary and contains at most one positive term. On any width-$(d+1)$ support with a large site use its actual height as $H$, all other sites bounded by $B$. If the site's offset is not a binary submask of $d$, (1) gives a multiple of $m$ below $m$, hence zero. Otherwise the result is a multiple of $m$ in $(H-m,H]$ since the maximum cannot increase. This is $m\lfloor H/m\rfloor$. A support with no large site gives zero. Take parity and subtract $m\Delta^d(q\bmod2)$ to finish. For (5) one may substitute any uniform max/sum bound through depth $d$ for (4).

For an interior large site $i$ with $d$ neighbors on either side define $S_\pm$ as the sum of the first $d$ left-edge readings of the outward word $(g_{i\pm1},\ldots,g_{i\pm d})$, starting at depth zero. If $g_i\ge m>dB$ then
$$
                      S_+=S_-=r_i\le dB. \tag{6}
$$
The two endpoint cones from $i$ each subtract exactly their edge sum because the peak wins all the way. Both endpoints have the identical value $mq_i$ by (5). If $B<g_i<m$, it must have $g_i\le dB$ by the same endpoint argument whenever one side fits. Equality of the edge sums alone is weaker than (5).

There is also a multi-peak version with no spacing restriction. If each support contains at most $s$ large sites, all with heights in $[m-M,m+M]$, and all other heights at most $M$, apply (1) with $H=m+M$ and error $2M$. When $2M F_s(d)<m-M$ and the cut is divisible by $m$, it must be exactly $m\Delta^d b$ for the large-site indicator $b$. Indeed the predicted low outputs are below $m$, and the predicted high outputs lie in $(0,2m)$. Thus in (5)'s parity conclusion replace $r$ by $g-mb$. Near-equal adjacent peaks can cancel by XOR.

## 5. On consecutive primes one fixed phase must flip

**PROVED using the [deep marker theorem](GILBREATH-DEEP-MARKERS.md) and [moving means estimate (2)](GILBREATH-DEEP-EXTENSION.md), including the cited density preprint.** Use the odd primes from 3 and the half-gaps $g_i$. Take a block of width $w\ge N^{17/30+\epsilon}$ of the first $N$ gaps and $1\le d\le\exp(c_\epsilon\log N/\log\log N)$ as in those results. Suppose the cut admits either reduction above with odd $m$, and write $v_i=q_i\bmod2$ in the isolated case, $v_i=b_i$ in the other. Then the prime signs $z_i=\chi_4(p_i)$ on the block have the form
$$
                   z_i=\sigma_i\,u_{i\bmod P},\qquad
 \sigma_{i+1}=(-1)^{v_i}\sigma_i,\qquad
 P=2^{\lceil\log_2(d+1)\rceil}. \tag{7}
$$
Indeed in bit notation the derivative of the corrected signs is $g_i-v_i\bmod2$. It is killed by $\Delta^d$, hence the corrected signs in bits are killed by $\Delta^P=1+S^P$. The template $u$ is fixed throughout the block. A change of sign is permitted **only** at an odd quotient in the isolated case. A large even quotient cannot restart an arbitrary phase.

Here are three restrictions on (7).

1. Every subblock supporting the uniform marker theorem has a flip, or else it has an exact sign period $P$. On a block of linear width there must be $\gg_{\epsilon} N^{13/15-\epsilon}$ flips by the disjoint packing, with the constant also depending on the width fraction.
2. Put $\mu=P^{-1}\sum u_j$. In the physical interval $I$ in [the moving means argument](GILBREATH-DEEP-EXTENSION.md), of length $Y\sim w$, let $K$ count the constant-phase pieces, $n_\pm$ count prime sites of each phase. With its selected modulus $q\le R(d)$, we have
$$
               dK+2|\mu|\min(n_+,n_-)\gg_\epsilon Yd/q. \tag{8}
$$
Indeed choose the comparison mean to be the template mean of the more frequent phase. The sign edits cost zero. For isolated peaks $K\le1+Y/(2m)$ because flips cross half-gaps at least $m$. Consequently if $m/R(d)\to\infty$, both phases must occupy $\gg Yd/R(d)$ prime sites and the template must have **nonzero** mean. This excludes a balanced underlying sign template even with an arbitrary even predecessor residue.
3. In the isolated case if $m/R(d)\to\infty$ and $\log(d+1)=o((\log N)^{1/4})$, the two phases each occupy $(1/2+o(1))$ of the primes in $I$. In fact for $n_I=n_++n_-$,
$$
 \sum_{p_i\in I}z_i=\mu(n_+-n_-)+O(KP).
$$
Use the [prime progression estimate (1)](GILBREATH-ARITHMETIC-TURNS.md) for moduli 1 and 4 on the constituent physical windows. It gives $n_I\asymp Y/\log N$ and a signed sum $O(Y\exp(-c(\log N)^{1/4}))$. Since $\mu\ne0$, $|\mu|\ge1/P$. Now $P^2\log N=o(R(d))$ directly from its definition. Hence both errors after division by $|\mu|$ are $o(n_I)$.

This changes the moving-means alternative for separated peaks. The pieces must be a single periodic template and its **negative**, with exact integer conditions at every interior peak. When both phases are forced, the missing argument is to exclude the flips themselves or to bound the cost of close peaks. An arbitrary odd strip can have many neighbors of comparable size and large residuals. In particular $m=3$ with ordinary nonzero neighbors falls outside the useful contrast range at growing depth. No proof of Gilbreath or of $x\ge3t$ follows.

**Reproduction.** Run `python3 -B gilbreath_nim_entropy.py` here. The [checker](gilbreath_nim_entropy.py) tests the charging inequality in 61,436 path, offset and block cases through length ten, 2,000 longer seeded paths and random integer comparisons, and short divisible cuts on one and two isolated peaks. It computes the full one-spike max/sum recurrence through depth 1024. The proofs do not extrapolate these numbers.
