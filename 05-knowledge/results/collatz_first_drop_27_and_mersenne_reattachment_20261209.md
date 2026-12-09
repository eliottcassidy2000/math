# First drop: a complete 27 cylinder and a restart obstruction on the Mersenne rail

Use \(T(x)=x/2\) on evens and \((3x+1)/2\) on odds. For odd-to-odd moves use \(F_a(x)=(3x+1)/2^a\), \(a=v_2(3x+1)\). Finite first drop from every starting integer greater than 1 is equivalent to Collatz, by strong induction. [Terras's coefficient stopping theorem and its distinction from genuine stopping](https://web.williams.edu/Mathematics/sjmiller/public_html/372Fa15/addcomments/Lagarias_3x%2B1AndItsGeneralizations.pdf) are the right context; an equality of the two stopping times does not by itself prove they are finite. [Recent bounded-run coefficient-crossing work](https://hexagonmath.org/2611.00459v4) also does not show global descent.

## 27 certifies a full residue class

For a fixed \(T\)-parity word of length \(j\) with \(b\) odd inputs, \(T^j(x)=(3^b x+C)/2^j\), with \(C\ge0\). Realizers are exactly one residue class mod \(2^j\). Let its least positive representative be \(r\) and its endpoint \(y=T^j(r)\). Then the exact excess is
\[
T^j(r+t2^j)-(r+t2^j)=(y-r)-(2^j-3^b)t.
\]
In particular a first coefficient crossing prunes an entire tail in its residue class, and if the least positive representative descends it prunes the whole class. Every earlier prefix in a first-crossing word has coefficient at least 1 and cannot descend. This is an exact arithmetic rule, not a statistical bound. The equivalent odd-only address uses the modulus \(2^{a_1+\cdots+a_b+1}\) when terminal oddness is prescribed.

For the seed 27 the first 37 accelerated exponents are
\[
1,2,1,1,1,1,2,2,1,2,1,1,2,1,1,1,2,3,1,1,2,1,2,1,1,1,1,1,3,1,1,1,4,2,2,4,3.
\]
Sum 59; the last odd states are \(3077,577,433,325,61,23\), and the final \(T\)-steps are \(61,92,46,23\). At every shortcut prefix shorter than 59, \(3^{\#\mathrm{odd}}\ge2^{\mathrm{length}}\); at 59 the gap \(2^{59}-3^{37}\) is \(126176846412426125>0\). Thus the first genuine drop is **exactly 59 for every \(x=27+t2^{59},t\ge0\)**, with landing \(23+t3^{37}\). The containing class mod \(2^{58}\) is not enough: the other half has the opposite parity at the last move and coefficient at least one at step 59. The 27-to-23 route is a physical macroscopic pruning step, not a test that uses all but the exact clock bit.

## A Mersenne word can restart in any finite binary continuation

For \(k\ge2\), start \(x=2^k-1\). Its first \(k-1\) odd-to-odd moves have exponent 1 and take it to \(2\cdot3^{k-1}-1\). The next odd arrival is
\[
y_k=\frac{3^k-1}{2^{v_2(3^k-1)}}.
\]
For a fixed \(s=v_2(k)\ge1\), \(v_2(3^k-1)=s+2\) by the elementary doubling identity \(3^{2j}-1=(3^j-1)(3^j+1)\). Write \(k=2^s u\), \(u\) odd. The base \(q=3^{2^s}\) satisfies \(v_2(q-1)=s+2\), and \(v_2(q^u-q^{u'})=s+2+v_2(u-u')\) for distinct \(u,u'\) (the same doubling identity plus odd factorization). Consequently \(u\mapsto(q^u-1)/2^{s+2}\) permutes **all odd residue classes modulo \(2^L\)** for every \(L\). In particular, any legal finite suffix word occurs after the first expanding run on one arithmetic class of Mersenne exponents \(k\), with arbitrarily large \(k\) in the class. For any prescribed finite suffix its entire execution stays above the original seed for all sufficiently large members, since it applies finitely many fixed positive affine slopes to \(y_k\asymp_s3^k\), while the seed is \(\asymp 2^k\).

Yet once \(k\ge b\), the terminal value has the **fixed ternary address** \(y_k\equiv-2^{-(s+2)}\pmod{3^b}\). So this family fills every finite binary cylinder while collapsing to a single 3-adic address. More generally for an auxiliary odd modulus \(m\) coprime to 3, write \(\operatorname{ord}_m(3)=2^h d\) with \(d\) odd. Refine the binary exponent class to fix \(k\bmod2^h\). Varying \(k\bmod d\) independently by CRT gives exactly \(d\) different endpoint values mod \(m\), after the affine normalization by \(2^{s+2}\). At \(m=7,s=1\) these are \(0,1,3\bmod7\), paired with \(1\bmod3\), giving exactly \(7,1,10\bmod21\). This clarifies what an odd clock can still see after a long signed binary run. It cannot pick the future binary word.

A direct lower bound on the first-drop time \(\sigma_T\) of \(2^k-1\) is \(\sigma_T>(k-1)\log_2 3\). After the first \(k-1\) moves its height relative to its seed is strictly bigger than \((3/2)^{k-1}\), and every \(T\)-step loses at most a factor 2. Similar growing words can be held in one fixed modulus class: choose \(x+1=M2^{L+1}\) for any fixed modulus \(M\) and requested run length \(L\); then each of the first \(L\) odd moves stays \(-1\bmod M\) and strictly grows. A finite clock with any ranking increasing in height within each class cannot force descent over a uniform bounded horizon on that class. The bound obstructs a restricted proof strategy; it does not imply an infinite positive growing run.

## What global closure must control

For an actual odd trajectory from \(x_0\), with \(S_b=\sum_{i=1}^b a_i\), the exact stopping criterion is
\[
S_b-b\log_2 3>\sum_{i=0}^{b-1}\log_2(1+1/(3x_i)).
\]
The right side is the additive carry budget. If no first drop below \(x_0\) happens it is at most \(b\log_2(1+1/(3x_0))\). An escaping orbit would have \(\limsup S_b/b\le\log_2 3\) by the vanishing Cesàro carry per move. A positive cycle has average strictly above that value, but over its minimum the two sides of the stopping inequality are exactly equal per period. Thus preventing escape and excluding nontrivial cycles require different control. To prove Collatz by this route one must force some **positive integer** orbit prefix to have excess halving budget larger than the accumulating carry, not just show finite coefficient crossing or high-density coverage. The Mersenne construction shows why finite suffix accessibility, even combined with one fixed ternary output, does not supply this pointwise estimate. Compare [Tao's logarithmic-density result](https://arxiv.org/abs/1909.03562).
