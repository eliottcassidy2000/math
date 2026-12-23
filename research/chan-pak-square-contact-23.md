# Square-sum edges between paired Hamilton counts. A split at 23 and 61

**PROVED, with a small FINITE-EXACT example.** An ordinary count $x$ with another board giving $7x$ supplies two vertices of the square-sum graph. For two such pairs, the only way to get two disjoint square-sum edges imposes an exact arithmetic restriction on either prime reading. The [sevenfold shell identities](chan-pak-seven-lift-shells.md) impose an additional obstruction at 23 that is absent at 61 and seven. With one extra ordered vertex in the second host, a simultaneous contact survives **only** on the singleton host among all hosts whose counts are units at three.

## 1. Crossed contacts on the odd axis

Use the ordinary square-sum graph on positive integers, with distinct labels adjacent if their sum is a square. Take four distinct odd labels $x,7x,y,7y$. The induced graph is a matching. Indeed $8x$ and $8y$ cannot be squares by their 2-adic valuations. Of $x+y$ and $7(x+y)$ at most one can be a square. A square in either of these positions requires $x,y$ opposite modulo four, whereas a crossed sum $x+7y$ or $7x+y$ requires equality modulo four. Thus two edges require exactly
$$
 x+7y=a^2,\qquad 7x+y=b^2. \tag{1}
$$

For a prime $x=p>7$ there exists an odd positive integer $y$ satisfying (1) with all labels distinct **if and only if**
$$p\equiv 1,9,25\bmod28.$$
The arithmetic assertion allows any $y$. It makes no assumption that $y,7y$ are realized as path counts.

Necessity follows first from $p$ being a nonzero square modulo seven. Also $a^2-7b^2=-48p$ forces seven to be a square modulo $p$, since otherwise $p$ divides both roots and hence $p^2\mid48p$. Quadratic reciprocity now forces $p\equiv1\bmod4$. These are precisely the displayed classes.

For sufficiency let $r^2\equiv7\bmod p$ by reciprocity. There are more than $p$ integer pairs $0\le u<\sqrt{3p}$ and $0\le v<\sqrt{3p/7}$. Subtract two with identical $u-rv$ modulo $p$, and call the difference $(c,d)$. Its nonzero norm $c^2-7d^2$ is a multiple of $p$ of absolute value below $3p$. Both $p$ and $2p$ are squares modulo seven, so the negative signs are impossible. At norm $2p$ divide $c+d\sqrt7$ by $3+\sqrt7$ to get integer coefficients since $c,d$ have equal parity. In either case we obtain $\xi$ of norm $p$. Write
$$A+B\sqrt7=(4+2\sqrt7)\xi(8+3\sqrt7)^t.$$
The norm is $-12p$, and $|B|$ grows unboundedly for $t\to\infty$. Taking $y=4B^2-7p$ gives roots $2|A|,2|B|$ in (1) and infinitely many distinct positive odd $y$.

Of the [three common exit roots at size 23](chan-pak-23-squares-and-three-children.md), given by $553+144(2,9,22)=(29^2,43^2,61^2)$, **only 29 passes**. In the Chan–Pak coordinates $i=(x-23)/2$, $j=(y-23)/2$, the only pair in $1\le i<j\le23$ satisfying (1) is $(3,15)$. This is a finite check on the actual odd readings, distinct from testing whether $i+j$ itself is a square. The next result realizes that pair on two explicit shells.

## 2. The one-vertex shift picks out 29 and 53

Let $E$ be any nonempty host, $H$ its ordinary Hamilton path count and $K_s$ its ordered $s$-path cover count allowing empty paths. Let $n=|E|$. Use the universally paired responses
$$
 R(E)=4K_3+10K_2-3H,\qquad S(E)=15K_2-7H.
$$
The underlying shell on a singleton has count 29 for $R$ and 23 for $S$. Both $7R$ and $7S$ are ordinary counts via the [paired-shell construction](chan-pak-seven-lift-shells.md).

Assume $3\nmid H$. Then (1) with $x=R(E)$ and $y=S(E\to1)$ holds **exactly at $n=1$**. The notation appends one sink, so $y=30K_2-7H$. Thus in particular no two-apex host yielding prime readings above three can pass this shifted test.

Use the [odd-cycle packing expansion THM-002](../01-canon/theorems/THM-002-ocf.md). In $K_s$ a packing of $c$ odd cycles on $v$ vertices contributes $2^c s^{n-v+c}$ by assigning each cycle and each uncovered vertex independently to a slot. Hence
$$K_2\equiv(-1)^n H\bmod3,\qquad K_3\equiv0\bmod3,\qquad K_3\equiv3^n H\bmod16.$$
The last congruence uses $v-c$ even, $3^2\equiv1\bmod8$ and the factor two for nonempty packings. Also $4\mid K_2$ for $n\ge2$.

When $n$ is even we have $x\equiv H,y\equiv-H\bmod3$, so both crossed sums are multiples of three. Were both squares, both would be divisible by nine, forcing $9\mid48x$ and contradicting $3\nmid x$. When $n\ge3$ is odd,
$$
 (x+7y)/4=K_3+55K_2-13H\equiv 2\bmod4
$$
since $H$ is odd. The first sum cannot be a square. Finally on the singleton $x=29,y=53$ and the physical readings give
$$29+371=20^2,\qquad203+53=16^2.$$

## 3. No host shift. Why the digit test separates 23 and 61

Now put $x=R(E)$ and $y=S(E)$. Take the literal two-newcomer flip counts $M_\pm=4K_3+9K_2\pm H$. The identity
$$S-15(R-M_-)=23H$$
has the following consequence. Just one prescribed congruence $M_-\equiv7R\bmod23$ with $23\nmid R$ rules out (1). It forces $S\equiv-90R\equiv2R\bmod23$, so the two sums are $15R,9R$ modulo 23. The multipliers have opposite quadratic character.

When both $M_\pm\equiv7R\bmod q$ on an odd modulus, one has $H\equiv0,\ K_2\equiv-6R,\ 4K_3\equiv61R,\ S\equiv-90R\bmod q$. Here is the resulting local test.

| prime | multiplier of $R$ in $R+7S$ | multiplier in $7R+S$ | both can be squares for a unit $R$ |
|---:|---:|---:|---|
| 7 | 1 | 1 | yes |
| 23 | 15 | 9 | no |
| 61 | 42 | 39 | yes |

At 61 the two multipliers are $15^2,10^2$ modulo 61. At seven and 61 both pass at **every** power when $R$ is a square unit modulo the prime. Each root lifts because its derivative is a unit. The [three-cover theorem](chan-pak-seven-lift-three-covers.md) realizes the prescribed triples of modular slot counts, even with the stated fixed weight and Nim sum. Passing these local tests alone does not imply integer-square contact. The obstruction at 23 applies specifically to the prescribed contact and the congruence, leaving unrestricted exact Chan–Pak targets open.

### A separate necessary condition on the literal flip itself

For $M_-+M_+$ to be a square one needs $2K_3+9K_2/2$ to be a square. For even $n\ge4$, $8\mid K_2$ by the packing formula, hence this expression is $2\bmod4$. At $n=2$ the actual pair is $71,73$ with sum $12^2$. At $n=1$ it is $29,31$ with nonsquare sum. At odd $n\ge3$, write $C$ for the number of directed spanning cycles up to rotation. The same expansion gives $K_2\equiv4C\bmod8$ and $K_3\equiv6C\bmod9$: only a single spanning odd cycle can contribute to either congruence. The square test modulo four then forces $C$ odd, and modulo nine forces $3\mid C$. Thus $C\equiv3\bmod6$ is necessary in every remaining case.

**Reproduction.** Run `python3 -B 04-computation/experiments/chan_pak_square_contact_23.py`. The checker verifies the four literal shell readings by their nonempty-run coefficients, all 253 pairs of shifted labels, the local multiplier table and sample Pell witnesses for the allowed primes below 5000. The unrestricted statements follow from the arguments above.
