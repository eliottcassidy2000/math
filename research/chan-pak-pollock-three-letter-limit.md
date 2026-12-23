# Why a three-choice decoder cannot set the ordinary height

**PROVED.** The signed trit decoder gives the requested integer at every width. On that same address the ordinary Hamilton count misses the requested integer by a power of its scale for almost every input. The result persists for arbitrary fixed prefix and terminal tournaments, a finite-state choice of three outgoing letters at each step, and any correction of degree at most three. The fourth letter must enter the choice of address in a substantial way.

The [contact flip](chan-pak-four-letter-quotients.md) $1021\to1121$ gives $23\to25$. Suppose a construction maintains a gain of two over an arbitrary word $w$. What else must it accomplish to give the requested pair $23+2x,25+2x$? Even if the gain identity holds, the lower count must equal $23+2x$. The following obstruction concerns that common height, independently of how a gain might be delivered.

## Ordinary count versus the integer read from a word

Use the [signed interval](chan-pak-six-carry-interval.md). Letter $2u_i+v_i$ on a transitive spine gives the win bits of apices $a,b$, with $a\to b$. Put
$$
 D(w)=\sum_{i=1}^n 2^{i-1}3^{n-i}(2v_i-u_i).
$$
Let $H(w)$ be the ordinary Hamilton path count. Allow any fixed tournaments $P,Q$ before and after the spine with all ordinary cross arcs forward and arbitrary fixed contacts to both apices. Either can be empty. All estimates are uniform in their orders and contacts, which may depend on $n$.

For $0\le x<3^n$, let $w(x)$ be the canonical address with $D(w(x))=x$ from the interval construction. For any real polynomial $R$ of degree at most three in the contact bits, the number of inputs with $H(w(x))=R(w(x))$ is
$$
 O\left(3^n(2/3)^{n/32}\right)=O\left((3^n)^{0.988467}\right).       \tag{1}
$$
For fixed $0<\epsilon\le1/2$, even
$$
 |H(w(x))-R(w(x))|\le 3^{(1-\epsilon)n}
$$
holds on only $O(3^n(2/3)^{\epsilon n/32})$ inputs. In particular one can use $23+2D$, $7(23+2D)$ or the [Pollock correction](chan-pak-pollock-and-the-ternary-ladder.md) $45D(3D+1)/2-1$ in either formula, including any sum of such expressions. One can also use any fixed rung $a=3,10,31,\ldots$, $a'=3a+1$, in the coefficients. A polynomial-size menu of offsets, ladders and frames retains a power saving by a union bound. This does not say which individual rungs succeed.

## The fourth difference in two orders

Let $h=H(P)H(Q)$, assigning the empty tournament count one. At four sites $i<j<k<l$ with consecutive distances at least two, the coefficients of the following monomials in $H$ are
$$
\begin{aligned}
 [u_i u_j v_k v_l] H &= h\, 2^{j-i+l-k-2},\\
 [u_i v_j v_k u_l] H &= h\, 2^{j-i+l-k-1}(1+3^{k-j-1}).           \tag{2}
\end{aligned}
$$
These are the two arrangements in the [four-contact formula](chan-pak-two-apex-four-contact-lift.md). Indeed a path can use only two comparisons per apex. Using all four selected contacts forces every vertex of $P$ into the first gap and every vertex of $Q$ into the last. Both incoming comparisons contribute minus signs. For the first monomial the apex order is $a,b$, with respectively two, one and two available gaps in the three intervening intervals. Reversing the first and last contacts for either apex would leave an intervening site without an available gap. For the second monomial both apex orders work. The two contacts of $b$ may come in either order in spine position, leaving three or one gaps in the central interval. Outside these intervals each unmarked spine site has one choice. This gives (2) and proves that changing the external contacts cannot eliminate either coefficient.

For exact hits take four successive blocks of $b$ sites, leaving one unused site between neighboring blocks. In order vary only $u,u,v,v$ on them. On each block take two different settings of the variable row, and form the alternating sum over the sixteen resulting words. Every monomial missing a block cancels. By the first line of (2) this sum for $H-R$ is
$$
 \frac h4
 \left(\sum_i 2^{-i}\Delta u_i\right)
 \left(\sum_j 2^j\Delta u_j\right)
 \left(\sum_k 2^{-k}\Delta v_k\right)
 \left(\sum_l 2^l\Delta v_l\right) \ne 0.
$$
Each factor is a difference of distinct binary integers up to a common scale. Thus at least one of the sixteen words fails, even if $R$ is any sum of functions each omitting one of the variable blocks.

For approximate hits instead vary $u,v,v,u$ on four consecutive blocks of size $b$, with gaps of sizes $1,g,1$. Arrange
$$
 g=\lceil(1-\epsilon)n\rceil+6,\qquad 4b+g+2\le n.
$$
Write $I,J,J',K,K',L$ for the last site of block one, first and last of block two, first and last of block three, and first of block four. Thus $K-J'-1=g$. In the second line of (2) extract the outer factors $\sum_i2^{I-i}\Delta u_i$, $\sum_l2^{l-L}\Delta u_l$ and the multiplier $h2^{J-I+L-K'-1}$. These are all nonzero integers. The remainder is
$$
 A_2 A_3+3^g B_2 B_3,
$$
where
$$
\begin{array}{ll}
 A_2=\sum_j 2^{j-J}\Delta v_j,& B_2=\sum_j 2^{j-J}3^{J'-j}\Delta v_j,\\
 A_3=\sum_k 2^{K'-k}\Delta v_k,& B_3=\sum_k 2^{K'-k}3^{k-K}\Delta v_k .
\end{array}
$$
The least power of two with nonzero coefficient in each $B$ has odd multiplier and hence cannot cancel. Also $|A_2 A_3|<2^{2b}<3^g/2$ since $g\ge n/2+6$. The alternating sum therefore has magnitude greater than $16\cdot3^{(1-\epsilon)n}$. The sixteen approximate inequalities are again incompatible.

## Turning this failure into a count

Fix the letters outside the four blocks. Allow independent word sets $S_1,\ldots,S_4$ in the blocks, each of size at most $3^b$. Each may have arbitrary internal dependencies. Sample independently and uniformly. Condition on the opposite row of each block, leaving $s_i$ equally likely settings of the variable row in block $i$. If the conditional density of good words is $p$, then
$$
 p^8\le \sum_{i=1}^4 1/s_i.
$$
Indeed apply Cauchy–Schwarz successively to duplicate blocks one, two and three. The probability that all eight resulting corners are good with the same fourth block is at least $p^8$. Equal draws in one of the first three blocks cost at most $1/s_1+1/s_2+1/s_3$. Otherwise at most one setting of the fourth block can work, by the sixteen-word calculation.

Averaging gives $\mathbb E(1/s_i)\le2^b/|S_i|$, since there are at most $2^b$ opposite rows. Jensen's inequality and multiplication by $\prod_i |S_i|$ give the bound
$$
 4^{1/8}3^{4b}(2/3)^{b/8}                                       \tag{3}
$$
for the number of good words. Indeed the bound before replacing every size by $3^b$ is increasing in each size. Empty sets contribute zero.

On an interval of $r$ free sites with any prescribed three-letter alphabet at each site, choose $b=\lfloor(r-3)/4\rfloor$ for equality, or $b=\lfloor(r-g-2)/4\rfloor$ for approximation. Sum over the unused letters. This gives
$$
 O\left(3^r(2/3)^{\max(0,r-g)/32}\right),                       \tag{4}
$$
using $g=0$ for equality and the trivial bound for short intervals.

Exactly the same argument works for a machine with $S$ states and at most three outgoing labeled transitions per state, possibly changing by position. Read the word in either direction. Partition paths by the states at all boundaries of the four blocks and three gaps, including both ends. For each of at most $S^8$ choices the word sets factor, and every length-$b$ block has at most $3^b$ words. Thus (4) costs at most a further $S^8$. This excludes even $S=\exp(o(n))$ for covering all $3^n$ targets. A machine allowed four outgoing transitions lies outside this argument.

## The canonical decoder and the hidden fourth digit

At width $j$ the decoder reduces $y$ to $(y-2^{j-1}d)/3$, choosing the unique admissible $d$ in $\{0,1,2\}$ when $y\ge0$ and $\{-1,0,1\}$ when $y<0$. If the residual never turns negative, apply (4) at $r=n$. Otherwise let $k$ be the width at the first negative residual. The prefix of length $k$ has fewer than $2^k$ possibilities, since $1-2^k\le y<0$ and the rest of decoding is deterministic. The suffix of length $n-k$ has only the three nonnegative digits at each site. By (4) the cost summed over $k$ is at most a constant times
$$
 3^n\sum_{k=0}^n(2/3)^{k+\max(0,n-k-g)/32}
 =O\left(3^n(2/3)^{(n-g)/32}\right).
$$
This proves (1) and its approximate version.

There is a quantitative necessity even for a decoder that abandons the canonical rule. Fix any schedule of one excluded letter per site. For all but a power-saving exceptional set of $x<3^n$, every word satisfying $D(w)=x$ and $H(w)=23+2x$ must use the excluded letter at **more than $n/500$ sites**. The same holds with $7(23+2x)$. To see this, prescribe the $j$ violations and apply the exact proof to the remaining $n-j$ positions in their original order. The binary uniqueness argument allows arbitrary skipped positions. The total is at most
$$
 O\left(\sum_{j\le n/500}\binom nj 3^{n-j}(2/3)^{(n-j)/32}\right)=o(3^n)
$$
with exponential saving. For $d=1/500$, the binary entropy $-d\log_2d-(1-d)\log_2(1-d)$ is less than $0.02082$, while $d\log_2 3+(1-d)\log_2(3/2)/32>0.0214$.

**OPEN.** With all four choices the corresponding bound $O(4^n2^{-n/32})$ still exceeds $3^n$. The argument leaves open target-dependent selection across the entire signed fiber, including the [switches preserving the projection and both Nim sums](chan-pak-four-switch-fiber.md). It also leaves open other constructions for prescribed ordinary counts and Chan–Pak itself.

**FINITE-EXACT.** Run `python3 -B 04-computation/experiments/chan_pak_pollock_three_letter_limit.py`. The [checker](../04-computation/experiments/chan_pak_pollock_three_letter_limit.py) tests both coefficients on all separated quadruples through width eleven with four backgrounds each, eight directed-triangle terminal cases by direct adjacency DP and the canonical decomposition for every nonnegative target through width ten.

## A direct lower bound for reading ordinary ternary targets

**PROVED.** Even the signed projection $D$ can be dropped from the obstruction. Give a deterministic machine the $n$ ordinary ternary digits of $x$ in $0\le x<3^n$, with leading zeros, in either order. At each position, using the current state and trit, it outputs one spine letter and chooses its next state. Both rules may depend on position and $n$. Allow the final state to select the outside tournaments and their contacts. Let $S$ bound the number of states in each layer. Then the fraction $p$ of inputs for which the actual output satisfies $H(w)=23+2x$ obeys
$$
 p^8\le 4 S (2/3)^{\lfloor(n-3)/4\rfloor}.                       \tag{5}
$$
The same holds for $7(23+2x)$ and every fixed injective polynomial of degree at most three in $x$. In particular the quadratic Pollock correction is injective for nonnegative inputs. A positive fraction of exact hits requires $\log_2 S\ge (\log_2(3/2))n/4-O(1)$ bits of memory. A polynomially small fraction still costs this many bits up to $O(\log n)$.

**Proof.** Split into four blocks of $b=\lfloor(n-3)/4\rfloor$ digits with a fixed separator position between each two. Take independent uniform input trits. Condition on all trits outside the blocks and on the states at both ends of every block. Within each block condition also on the opposite output row, as in the exact four-block argument. The four input strings are now independent, each uniform on some set of size $s_i$. The target polynomial in $x$ has zero mixed difference on the four input blocks, because $x$ is a sum of four separate block contributions and a constant.

Run the same three Cauchy–Schwarz steps on **input strings**. If two different strings on a duplicated block give the same output row, the two corresponding corners cannot both succeed. They would give identical tournaments for different targets, since all boundary states and other output rows are fixed. Thus unless the two input draws coincide, every successful duplication has distinct output rows. The fourth block can again have at most one successful input, by the sixteen-corner calculation for distinct rows and injectivity for identical rows. This proves the conditional bound $p_{\rm cond}^8\le\sum_i 1/s_i$.

Given the state entering a block, its independent uniform trit strings split into at most $S2^b$ classes according to the exit state and opposite output row. The size of the sampled class is exactly $s_i$, since the machine is deterministic. Averaging its reciprocal thus costs at most $S2^b/3^b$. Averaging over entering states and using Jensen gives (5). This argument permits all four letters in the output alphabet. A decoder with repeated passes, unrestricted memory, or extra output sites is outside the stated model.

**Variable-length output.** Permit any number of letters at each transition, including zero. Let $p$ count only successful inputs emitting at most $m<n\log_2 3$ letters in total, as a fraction of all inputs. Set $D_*=n\log_2 3-m$. Then
$$
                 p^8\ll (n+1)^{24} S\,2^{-D_*/4}.               \tag{6}
$$
In particular $n+o(n)$ sites still require a linear number of memory bits for inverse-polynomial success.

For each successful input follow $j\log_2 3$ minus the number of letters emitted through step $j$. This quantity increases by at most $\log_2 3$ per step and finishes at least at $D_*$. Cut at its first crossings of $D_*/4,D_*/2,3D_*/4$. It suffices to consider $D_*>4\log_2 3$, since otherwise (6) is trivial. Every resulting block of $b_i$ trits emitting $l_i$ letters satisfies
$$
                 l_i\le b_i\log_2 3-D_*/4+\log_2 3.
$$
Take a union over at most $(n+1)^3$ fixed partitions. In each partition impose only these four length bounds, dropping the first-crossing requirement. Condition now on block boundary states, each emitted length, the first and last emitted letters if present, and the opposite output row. This separates the variable positions by at least one unchanged site between blocks. A block too short to vary cannot have two distinct successful input strings with the others fixed.

Given the entering state, the number of possible classes satisfying the length bound is at most
$$
 16S\sum_{0\le l\le b_i\log_2 3-D_*/4+\log_2 3} 2^l
 \le 96 S\,3^{b_i}2^{-D_*/4}.
$$
Use the previous conditional argument, counting zero success on classes violating a length bound. The average reciprocal class size restricted to allowed classes is at most $96 S\,2^{-D_*/4}$. Summing the resulting probability bound over partitions proves (6). This allows variable output lengths but still assumes one pass in order. A second pass or a freely chosen word after seeing the entire target is outside this theorem.

## What doubling costs

The same proof with binary input replaces $\log_2 3$ by $1$ in the deficit, and $3^{b_i}$ by $2^{b_i}$ in the denominator of the class estimate. For targets $23+2x$ or $7(23+2x)$ with $n$ input bits, suppose the output is guarded as $33w00$. Even with the permitted outside frames,
$H\ge3^{|w|}$.
Use the first guards to start the middle and last paths, the final guards to end the first and middle paths. Put one path of the prefix in the first slot and one path of the suffix in the last. Every letter of $w$ has three independent slots. Hence success forces $|w|\le n/\log_2 3+O(1)$ and even a polynomially small success fraction needs at least
$$
 \tfrac14(1-1/\log_2 3)n-O(\log n)
$$
bits of state. This quantifies why reading a succession of doublings locally cannot by itself repair the common height in this model. Without guards the output may be longer and this last application need not hold.
