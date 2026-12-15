# Four paid dates and Nim weight six, even with a growing prime wheel

**PROVED for synthetic positive integer tapes.** Fix any odd $M\ge7$ and $j\ge4$. Put $p=$ least power of two greater than $2j$ and $T=2^jp$. There is a positive word $u$ of half-gaps of length $2T-p+3$ with the following properties.

* The successive odd labels obtained by starting at a suitable odd number and adding the gaps $2u_i$ are **all coprime to $2M$**. In fact their doubles lie in $\{1,-4,-8\}\bmod M$.
* At time $T+2$ there is a positive base of span $D=T/4$ in $\{1,4\}$ with $j-2=(1-o(1))\log_2 T$ separate four-runs. The fours are singletons and **all have the same actual top winner**. The triangle ends at three and the displayed base is its last entirely positive row before the apex.
* On that selected winner there are exactly four positive payments and their [paid Nim weight](GILBREATH-SPARSE-PAYMENTS.md) is exactly six. Each constituent switch to three has the same property, though the third payment date depends on its run.
* The maximum gap in half units is $O(M\log T)$, the mean is $\asymp M$, and the selected top gap is $O(M)$. All bounds are uniform in $M,j$.

Consequently we may take $M$ to grow arbitrarily slowly, including taking odd primorials. We can also choose $M\asymp\log T$ containing all odd primes through a small constant times $\log\log T$ by the prime number theorem, multiplying the primorial by a suitable odd integer. This gives mean order $\log T$, maximum $O(\log^2 T)$, and selected height $O(\log T)$. In a different regime one can cover **every** prime up to the number of labels, so the tuple of offsets is admissible for every prime. This last assertion does not give the preceding size bounds with $M\asymp\log T$.

The distinction from actual consecutive primes is essential. This construction chooses offsets and a starting residue. It does not make the labels prime or prevent intervening primes. Its very small alphabet modulo $M$ is a visible weakness. In particular the first long stretch is periodic. The prime-switch tests have information missing from the wheel.

## The desired second row

Use the [one-site construction and its lift to height four](GILBREATH-ONE-EXIT-LOWER.md#making-the-exits-come-from-one-starting-site). Retain only its prefix
$$
 w=(1^T,\text{ a word of length }T-p+1\text{ with fives at }s_l=T-T/2^l+l,\ 0\le l<j,\text{ and zeros elsewhere}).
$$
Core offsets start at zero. Set $P_i=2^i p$ and $m_i=P_i-j-1+i$. At depth $T$ from $w$ read distances $x=T-1-\text{column}$ in $[m_1,m_1+D]$. This uses only the retained prefix since $m_1=2p-j\ge p-1$. The right endpoint in distance coordinates is strictly between $m_{j-2}$ and $m_{j-1}$. The construction gives fours precisely at $m_1,\ldots,m_{j-2}$ with ones elsewhere, all from the five at $z=T+s_1$. The one payment on the path from that five to the four at $m_i$ occurs on step $T-P_i+1$ from $w$.

The endpoints are four and one. The next row has only zeros and threes. After normalization the binary Pascal rule at dyadic span $D$ sees exactly the two different endpoints. The apex is three. Any intervening entirely positive row would be constant three and kill the apex. This interval is therefore an actual positive stage, not just a collection of comparisons in separate cones.

## Two inverse rows

Take
$$
             c=(M+5)/2,\qquad a=M+(-5\cdot4^{-1}\bmod M)
$$
with the least nonnegative remainder. We construct $Du=v,\ Dv=w$. For the first $T$ entries use repeated periods
$$
       v:\ (c,c+1,c+2,c+1),\qquad
       u:\ (a,a+c,a-1,a+c+1).
$$
At index $T$ put $u_T=a,\ v_T=c$, closing both cycles. The first $T$ entries of $Dv$ are one. On the core maintain $v$ in $\{c,c-5\}$, toggling precisely on each five of $w$. For every remaining step of $u$ put
$$
       u_{T+i+1}=u_{T+i}+(-1)^{i+1[v_{T+i}=c-5]}\,v_{T+i}.              \tag{1}
$$
These are ordinary signed increments. Thus $|u_{r+1}-u_r|=v_r$ and $|v_{r+1}-v_r|=w_r$ at all locations.

In the sequence $v_T,v_{T+1},\ldots$ the first block has length one. The successive completed blocks have odd lengths $s_{l+1}-s_l=T/2^{l+1}+1$. At every block the increments in (1) start positive and alternate. Each completed block raises the level by its value. Hence all $u_i$ are positive. Block number $l$ starting with zero has height in $u$ at most $a+(l+1)c$. Summing these bounds over lengths $1,T/2+1,T/4+1,\ldots$ and the final remaining block of length $O(p+j)$ gives total $O(MT)$, with a matching lower bound from the prefix. At the central five $w_z$, the winner in $v$ is $v_{z+1}=c$. Its winning parent is $u_{z+2}=a+M+c$ since the two preceding blocks contributed $c$ and $c-5$. The two new comparisons both pay positively.

## Why the wheel closes

Modulo $M$ we have $4a=-5$ and $4c=10$. The first period of $4u$ is therefore $(-5,5,-9,9)$, of sum zero. On the core, $4v$ equals $10$ or $-10$, so the sign in (1) makes the increments of $4u$ alternate between $10$ and $-10$, starting at $10$. Thus $4u$ alternates between $-5$ and $5$. Starting with an odd label $b$ such that $2b=1\bmod M$, twice every label is congruent to $1,-4$ or $-8$. All are units for every odd modulus. For the admissible-tuple conclusion, take $M$ divisible by each odd prime up to the number of labels. Larger primes have more residues than the number of offsets and parity is already fixed.

## The cost on one actual path

The positive dates leading through the four at $m_i$ to a three and then through zeros to the surviving apex, when that four is the winner, are
$$
                   1,\quad 2,\quad T-P_i+3,\quad T+3 .
$$
Their weights $w(t)=\operatorname{popcount}(t\operatorname{\,XOR\,}2t)/2$ count the runs of ones in the binary expansion. They are $1,1,2,2$. In fact $T-P_i$ is a single block of high ones, separated from the low pair in $3$. The loss in height is $a+M+c-3$, different from the number or binary weight of the dates. Increasing the wheel can increase that loss without adding any dates. The same example therefore limits both the merger argument and a direct identification of Nim weight with lost height.

**FINITE-EXACT.** Run `python3 -B gilbreath_wheel_lift.py` here with NumPy. The [checker](gilbreath_wheel_lift.py) traces literal winners, dates and weights for $4\le j\le8$ with $M=7,9,15,105,1155,15015$, plus $j=4,p=64,M=105$. At $j=8$, $M=15015$, six fours share the actual height 48,800 at the top. The last positive base starts at column 6,087 on row 8,194 and the apex is three on row 10,242. Separate exact big-integer checks construct the two inverse rows and admissibility wheels for 500, 1,012 and 2,036 labels.
