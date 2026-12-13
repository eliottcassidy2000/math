# Two separated pulses give the exact binary front in a Gilbreath strip

**PROVED.** Start an $F$-site strip with arbitrary integers in $\{0,1,2,3\}$ and supply a prescribed binary input from its right. After $T$ updates every initial strip is binary **if and only if** the input has two ones at times $i<j$ with
$$ j-i\ge F,\qquad j\le T-F. $$
The shortest possible reset takes exactly $2F$ updates at **every** width. A length-$2F$ word succeeds exactly when positions $0$ and $F$ are ones, giving $2^{2F-2}$ optimal words. The earlier [strip census](../hardy_gilbreath_boundary_control_and_modular_limit_20261212.md) proved the lower bound through width eleven by exhaustive search; the [binary-entry proof](../gilbreath_binary_entry_20261019/RESET_PROOF_REVIEW.md) supplies a two-pulse upper bound. The criterion here classifies every drive and constructs a counterexample to each unsuccessful one.

## The integer prime boundary

Write $Dx_i=|x_i-x_{i+1}|$. In the prime array, the first difference row is $1,2g_0,2g_1,\ldots$, where $g_i$ is the half-gap between the $(i+1)$st and $(i+2)$nd **odd** primes, indexed from $i=0$. Write $l_r$ for the left entry at positive depth $r$. Then
$$ l_1=1,\qquad l_{t+2}=|l_{t+1}-2(D^t g)_0|. $$
Consequently Gilbreath's conjecture is equivalent to $(D^t g)_0\in\{0,1\}$ for every $t\ge0$. At the first failure a normalized apex $2$ gives the literal boundary $|1-4|=3$. Inside a binary window $D$ is XOR; on the physical values $0,2$ it is twice XOR. For general integers dropping the magnitude loses the update rule, and reducing it modulo two loses precisely such a hot value. [Odlyzko, *Iterated absolute values of differences of consecutive primes*](https://www-users.cse.umn.edu/~odlyzko/doc/arch/gilbreath.conj.pdf) · [Chase, Hunter and Tao, random-model theorem and deterministic inverse estimates](https://arxiv.org/abs/2607.08712)

## Complete classification for a finite cone

Prepend $F\ge1$ arbitrary cap-three sites to a fixed binary suffix $b$ of length $B\ge1$. Call the resulting apex, after $F+B-1$ updates, forced binary if it belongs to $\{0,1\}$ for every such prefix. Write $d_j=(D^jb)_0$ for $0\le j<B$. If $b\ne0$, let $s$ and $h$ be the first and last indices with $d_j=1$.

**PROVED.** The apex is forced binary precisely when $b\ne0$ and $h-s\ge F$. Whenever it is not forced, two legal prefixes that differ by two at the **leftmost site only** have apices $0$ and $2$.

For a binary tape write $\Delta$ for adjacent XOR. The triangular relation
$$ d_j=\sum_{i=0}^j\binom ji b_i\pmod2 $$
is its own inverse: the squared matrix has $(j,i)$ entry $\binom ji2^{j-i}$ before reduction. Thus the first one in $b$ is also at $s$. Set $a_b=h+1$. The Newton expansion $b_i=\sum_jd_j\binom ij\pmod2$ shows that row $a_b-1$ is constant one and the next row zero, when it exists. For any extension of $b$ by arbitrary parities on the left, its last nonzero parity row likewise is constant one. Write its depth as $a-1$. It cannot be earlier than the suffix's last nonzero row, so $a\ge a_b$.

Suppose this extension has a hot integer apex. Then at least one entry at depth $a-1$ is $3$: that row consists of odd entries, and if all are $1$ its descendants are binary. The length-$a$ input interval yielding that $3$ must consist entirely of extremes $0,3$. To see this maximum-rigidity fact, one of the two preceding subintervals has apex $3$ and the other $0$. Inductively all inputs of the first are extremes. As a function of the one omitted endpoint, the other apex is a succession of folds against extremes, each the identity or reflection on $[0,3]$. Its zero output forces an extreme endpoint too. This is the maximal-value case of the [parentage/rigidity argument](../gilbreath_binary_entry_20261019/RESET_PROOF_REVIEW.md).

An extreme interval lying entirely in $b$ would be all zeros, inconsistent with its odd apex. An extreme interval starting in the uncertain prefix must end before the first $1$ of the suffix. Its length is therefore at most $F+s$. If $a_b>F+s$, the hot apex is impossible.

Conversely, assume $a_b\le F+s$. Extend the parity tape uniquely backwards through $F$ sites imposing $\Delta^{a_b}p=0$ at every newly formed window; the leftmost coefficient of this recurrence is one. The resulting row at depth $a_b-1$ is constant one, since consecutive entries there agree and its restriction to $b$ is one. Make the first $a_b$ integer sites equal to $3p_i$. This is compatible with the fixed suffix because the part of this interval in $b$ consists of its initial zeros. Set the other free sites to $p_i$. For a second prefix toggle the first value $0\leftrightarrow2$ or $3\leftrightarrow1$. Through depth $a_b-1$ its successive right neighbors depend only on the unchanged extremes, so each update preserves the difference of magnitude two at the first site. Every other site agrees. At this depth the two first entries are $1$ and $3$. There is still at least one further update, since $a_b\le F+s\le F+B-1$. The next rows are entirely $0,2$ and differ at their first site, where the two values are interchanged. XOR preserves this single leftmost difference through the final update. For the all-zero suffix take the all-zero prefix and change only its first site to $2$. This proves both the converse and the hostile-witness assertion.

## The moving front and its timing law

Number input times starting at zero. At tick $t$ update the last strip site against $u_t\in\{0,1\}$, simultaneously updating other sites against their right neighbors. For a site with $f$ mutable sites at or to its right, its $T$-tick cone has $f$ free entries and $B=T-f+1$ fixed binary entries when $T\ge f$. Choose these by inverse Pascal transformation from $(u_0,\ldots,u_{T-f})$. Evolving that tail reproduces the actual port value at every instant in the cone. Its two end indices are exactly the first and last visible input ones. If $T<f$, the cone is wholly free and a single isolated $2$ can persist. Applying the cone theorem proves the stated timing criterion with $f$ in place of $F$. Since it is weakest for the rightmost sites, the length of the suffix forced binary is exactly
$$ \min\!\left(F,\ \max_{0\le i\le j<T:\ u_i=u_j=1}\min(j-i,T-j)\right), $$
with empty maximum zero. Under continuing binary input a full reset is permanent. Different uncertified cells can have different hostile prefixes.

Let $i$ be the first input one, and let $j$ be the first one at or after $i+F$. The exact universal reset time is $F+j$ if both exist, and infinite otherwise. Under independent Bernoulli($p$) input with $0<p\le1$, the excess above $2F$ is the sum of two independent geometric counts of failures before success. The two inspected portions of the stream are disjoint, and the stream after $i+F$ is independent of the first waiting time. In particular its mean is $2(1-p)/p$, independently of width.

**Collatz consequence for every positive starting integer.** Drive the strip by the parities of the halved map $T(n)=n/2$ for even $n$ and $(3n+1)/2$ for odd $n$. Then the exact reset time is
$$ 2F+v_2(n)+v_2\!\left(T^{v_2(n)+F}(n)\right). $$
From a positive integer the waiting time to an odd state is its two-adic valuation. This proves finite resetting for *each* such input, using only the specified finite orbit segment. The cycle starting at $1$ supplies the repeated word $10$, giving $F+2\lceil F/2\rceil$. In the unhalved convention $1\to4\to2\to1$, the repeated word is $100$, giving $F+3\lceil F/3\rceil$. For Haar-uniform two-adic input the halved parity bits are independent fair bits: each length-$k$ word selects exactly one residue modulo $2^k$, by lifting its successive parity constraints with odd branch multipliers. Thus the probability of excess $m$ is $(m+1)/2^{m+2}$ for $m\ge0$. These driving words define a coupling of the two systems. No return to the positive-integer base cycle or identification with an actual prime-gap control is required.

## Reading a parity word back from its reset times

**PROVED.** For any infinite drive $u$ with infinitely many ones, the exact reset times over all widths determine every bit. If $i$ is the first one then
$$ i=\liminf_{F\to\infty}(\tau_F(u)-2F),\qquad
   u_{i+F}=1\quad\Longleftrightarrow\quad\tau_F(u)=2F+i. $$
Indeed $\tau_F=F+\operatorname{next}_u(i+F)$, where $\operatorname{next}_u(s)$ is the first one at or after $s$. The lower bound $2F+i$ is attained infinitely often. The bits before $i$ are zero and $u_i=1$. In particular these clocks determine an entire halved Collatz parity word, and therefore its two-adic input by parity coding.

There is also a tail version. For drives $u,v$ with first ones $i_u,i_v$, the two words differ at finitely many positions **if and only if** there is an integer $d$ such that
$$ \tau_{F+d}(v)=\tau_F(u)+d\qquad\text{for all sufficiently large }F. $$
Taking the lower limits forces $d=i_u-i_v$. The two next-one functions are then evaluated at the same absolute position $s=i_u+F$. They eventually agree precisely when the bits eventually agree. If $m$ is the last absolute position of unequal bits and $m>\max(i_u,i_v)$, the **last** width violating the translated equality is exactly $m-i_u$: at $s=m$ exactly one next-one function returns $m$; beyond it every answer agrees.

Apply this to the native parity word of a Haar two-adic $x$ and that of $y=(x-2)/9$. Their almost-sure finite edit, its two extra ones in the second word, and its inverse-square-root stopping tail are [the previously proved affine coupling](FORWARD-DENOMINATORS.md). The optimal strip clocks thus agree eventually after the unique width/time shift $d=v_2(x)-v_2(y)$. Its distribution is
$$ \Pr(d=0)=\tfrac12,\qquad \Pr(d=k)=2^{-|k|-2}\quad(k\ne0). $$
On odd inputs both valuations vanish. At $v_2(x)\ge2$ one has $v_2(y)=1$, and at $v_2(y)\ge2$ one has $v_2(x)=1$, giving the other masses since both arguments are Haar. The last violating width also has an inverse-square-root tail and infinite mean. In fact the loss of the initial offsets has an exponential tail; for a lower bound take $m>2n$ and both offsets at most $n$, and for an upper bound use $m>n$. At $x=11$, $y=1$, the alignment shift is zero and the last violating width is $8$. In absolute time the contact indicators in the reconstruction formula include exactly two additional ones on the second word, counting the initial one as well. Each single Haar marginal still has the same clock law for every bijective odd-affine input substitution; distinguishing an unrestricted four-input Nim count requires their joint behavior.

## What this certifies for the primes

At any target $t$, cut the cone for $(D^tg)_0$ at an earlier row and take its full remaining interval. If that interval has a cap-three prefix and a binary suffix whose first and last nonzero Pascal coefficients are separated by at least the prefix length, the target is binary. Entirely binary intervals are already safe. This is a sharp test under exactly that partial information. A failed test supplies hostile cap-three prefixes; the actual prime prefix can still be safe. To prove Gilbreath from these certificates one would have to establish sufficient cuts for every target, or control the prime prefixes on those that admit a hostile alternative. The finite strip result alone does not do so.

**FINITE-EXACT.** The following cuts start at site zero of $D^t g$. In each row the actual $F$-site strip begins with maximum $2$ or $3$, and its right neighbor remains binary for the full reported horizon. The last two columns give the first guaranteed reset over *all* cap-three initial strips under that actual drive and the first reset of the particular prime strip.

| Width $F$ | Cut $t$ | Guaranteed ticks | Actual ticks |
|---:|---:|---:|---:|
| 3 | 0 | 8 | 1 |
| 5 | 0 | 12 | 1 |
| 11 | 0 | 22 | 2 |
| 16 | 1 | 32 | 3 |
| 32 | 8 | 66 | 1 |
| 64 | 9 | 128 | 1 |
| 128 | 8 | 258 | 6 |
| 256 | 12 | 512 | 7 |

Run `python3 -B 05-knowledge/results/nim39_fraction_dynamics_20261210/gilbreath_boundary_front.py` at the repository root. It exhausts 1,020 fixed-tail tests with all cap-three completions at widths one through four, tests 87,354 entire drive prefixes through length $2F+3$ at widths one through six against the reachable integer state sets, and extracts the eight displayed prime cuts.
