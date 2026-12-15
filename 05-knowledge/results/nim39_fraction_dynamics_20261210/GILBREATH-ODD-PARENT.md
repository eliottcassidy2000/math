# Find the one paid switch from the odd parents and a neighboring gcd

**PROVED on arbitrary nonnegative integer words.** The last positive payment of a given winner has a lower bound computable from any supporting cut. If the winner pays **exactly once** after that cut, the bound gives the **exact date**, without knowing the winner's height, source or parity. For an even winner paying into an odd survivor the calculation also recovers the incoming height, switch column and every direction on the actual path. It does not assume a height cap, an aligned time grid or a bound on turns. The method takes $O(N\log N)$ word operations and $O(N)$ space for a cut of length $N$, counting a gcd as one operation. This is a necessary test for a proposed schedule, with a sufficient version below.

At a first failure of height two, the [last-one identity](GILBREATH-FIRST-FAILURE.md) fixes an odd survivor $X=3$. If the four dates are $1,2,k,s+1$ with the third payment one, look only at **row two** in the support of $X$. The method finds both $k$ and the selected column without testing every four or giving credit for any neighboring switch. The [prime computation](#what-happens-on-consecutive-primes) below allows arbitrary free turns on this same path.

## The two paths disagree at the payment

Write $A(t,i)=(D^t g)_i$, with $D$ adjacent absolute difference. Fix an apex $A(s,u)=X>0$ and a row $r<s$. Its cut is the word $w=A(r,u\,..\,u+s-r)$. A winner follows the larger parent backwards, paying the smaller parent's value in the forward direction. Assume first that the winner has exactly one positive payment in $(r,s]$, at $k$, that the earlier height $H$ is even, and that $X$ is odd. Thus $m_k=H-X$ is odd.

From the odd apex, **follow the unique odd parent**, even when the other parent is larger. Let $y_j$ be the column so obtained on row $j$, $r\le j\le s$. This uses only the input parities because $D$ reduces to the binary forward difference. The route agrees with the winner through row $k$ coming backwards. At step $k$ it follows the **losing** parent. This is the distinction lost in substituting [the parity route for the winner](WINNER-BOARD-TOLLS.md).

The supporting intervals on row $r$ are $I_j=[y_j,y_j+j-r]$. Read them in increasing order. Start at $z=y_r$ and let $L$ be the last row of the first straight stretch, meaning that $I_{r+1},\ldots,I_L$ all expand on the same side. At least one step is available. List the entries **added** to $z$ in order as $e=(e_1,\ldots,e_{L-r})$, reversing spatial order for left expansion. Define
$$
 G=\gcd(e_1,\ldots,e_{L-r}),\qquad
 c_i=\bigoplus_{a\subseteq i} (e_{a+1}/G\bmod2)
 \quad(0\le i<L-r),                                               \tag{1}
$$
with binary submask inclusion. Reject $G=0$ before dividing.

Then necessarily
$$
 \boxed{\quad H=G,\qquad k=r+1+\max\{i:c_i=1\},\qquad x_k=y_k.\quad} \tag{2}
$$
Furthermore $A(r,z)\equiv\pm X\bmod H$. Thus a prescribed jump $4\to3$ forces an entire neighboring interval of multiples of four with gcd exactly four. Once this gcd is checked, the date uses just their bits after division by four.

### Proof

The parent of height $H$ at row $k-1$ has had only zero payments since row $r$. Its **whole** cut is divisible by $H$ by the [route gcd identity (2)](GILBREATH-ROUTE-GCD.md). It covers all but one end of $I_k$. The remaining end is odd, since the other parent is odd and all its other inputs are even. A single odd endpoint in the cut stays at the same end at every difference. Consequently the odd path from $r$ through $k$ expands straight away from that endpoint, which is $z$. In particular $L\ge k$. The extra endpoint undergoes folds against multiples of $H$, proving the residue condition.

At the $i$th straight expansion the sibling of the odd parent is exactly
$$
                         b_i=(D^{i-1}e)_1 .
$$
Here $e$ is indexed from one. Up to $k-r$ these readings are multiples of $H$ and the last of those equals $H$. Afterwards they are zero through $L-r$, since the actual winner is odd and skips zero at each of those steps. Therefore $\gcd_i b_i=H$. The full left boundary of an absolute-difference triangle has the same gcd as its base, either by successive inversion or by the straight route identity. This gives $G=H$. The normalized readings $b_{i+1}/G\bmod2$ are exactly (1). Their final one occurs at $k-r-1$, proving (2). Equivalently $D^{k-r-1}e$ is **constant $H$**, because all subsequent boundary readings vanish.

For the actual directions above the switch restrict to the first $k-r$ entries of $e$ divided by $H$. That triangle has apex one. Its odd path is the winning path by the zero payments. Use the parent opposite the original odd path at $k$ and the original odd path from there down to $s$. This specifies all directions, including when the path turns immediately after the payment.

### A sufficient version with caps

Suppose the computation predicts $H$ even and $0<X<H$ odd, and the following additional checks hold.

* The first $k-r$ entries of $e$ are at most $H$.
* The height of the odd parent at the proposed switch is $H-X$.
* The row-$k$ cut of the given odd apex consists only of zeroes and $X$.

Then the claimed payment and survival hold. The normalized incoming cut is binary and has odd apex, hence the incoming parent is $H$ with no earlier loss. At $k$ the output is $X$. The last cut divided by $X$ is binary, so the odd path from the apex back to row $k$ has no loss and hits precisely this switch. In the second check, if $0<A(r,z)<H$ the odd value starts at $A(r,z)$ and is reflected about $H/2$ once per one among $c_0,\ldots,c_{k-r-2}$, because the opposing heights are then exactly zero or $H$.

**Failure boundary.** Even with $H>X=3$ the forecast alone need not be sufficient. On $(7,4)$ it reports an incoming four, yet the four loses to seven. This is the smallest possible length. On $(1,5,4)$ the same reversal occurs at time one and a second payment follows. Length three is the first possible length for two payments. The capped checks retain the orientation and later survival missing from the forecast.

## One date for every parity, and a lower bound without a budget

**PROVED.** Let $k_*$ be the final positive payment date after the cut, setting $k_*=r$ if there is no payment. Divide the entire cut by its positive gcd $d$. All subsequent entries and payments are scaled by this factor. From now on use $X$ and $H$ in normalized units. The parity of the normalized apex follows from the cut.

* **Even $X$.** Let $a$ be the last offset of an odd left boundary reading in the normalized triangle. Compute it by the binary Pascal transform of the whole cut. Put $F=r+1+a$.
* **Odd $X$.** Compute the odd parent path above. Let $p$ be the first $j$ for which the normalized cut on $I_j$ has gcd one. Let $q$ be the right side for $k$ in (2), setting $q=r$ if the neighboring word is zero. Put
  $$
                         F=\max(p,q).
  $$

Then $F\le k_*$, with **equality for zero or one payment**. This can also be applied independently to nested cuts. If it gives $F>r$ but the sole candidate date $F$ is impossible, there must be at least two payments after $r$.

Indeed $A(k_*,\cdot)$ in the support of the apex is divisible by $X$, by the route identity. For even $X$ all its parities vanish, so $F\le k_*$. Some earlier left reading is odd, since the normalized cut has gcd one and the Pascal map is invertible. With exactly one payment, $\gcd(H,X)=1$ by the same identity. Then $H$ is odd and row $k_*-1$ is constant in parity, hence odd throughout this support. This gives equality. A payment-free winner has normalized height one.

For odd $X$, the odd path follows the winner at least back to row $k_*$. The gcd on $I_{k_*}$ equals the gcd of the full normalized cut, since all subsequent payments are zero. Thus $p\le k_*$. All skipped siblings on this odd path at dates after $k_*$ vanish. This includes those still on the initial straight stretch, so $q\le k_*$ as well. In the one-payment case with $H$ even, (2) gives $q=k_*$. With $H$ odd the only payment is even, so the odd path follows the actual winner throughout. Its running gcd is $H>1$ until the payment and one from then on, giving $p=k_*$. The two tests can therefore be combined by taking their **maximum**, without guessing the incoming parity.

**Strictness.** On $(1,5,4)$ one gets $F=1$ and $k_*=2$ in local dates. Earlier payments can already have made the gcd primitive, and the final payment can lie beyond the initial straight stretch. A lower bound on the last date is not a lower bound of the same size on the number of payments.

**Cost.** To get the odd path through $n$ steps, jump from the base by a dyadic $b$ with $n/4<b\le n/2$ for $n\ge2$. This costs one XOR at distance $b$ per output bit. Recurse first on that shorter row to determine the ancestor at time $b$, then on its $b+1$ inputs. The two depths sum to $n$ and shrink geometrically on each branch. This gives $O(n\log(n+1))$ operations and linear space. For (1) do the binary subset transform by XORing each entry containing bit $b$ with its partner lacking that bit, one bit at a time. Initial segments are closed under taking submasks. All gcd scans are linear in word operations.

## What happens on consecutive primes

**FINITE-EXACT.** For the **50,847,532** half-gaps from 3 through the last prime $999999937$ below $10^9$, consider **every column and every positive depth**. Write $P$ for the number of positive payment dates of the strict winner, $V$ for the sum of binary one-run counts of those dates and $I$ for their total integer cost. The greatest depths under each individual constraint are as follows. Columns are zero based, with one witness given at the greatest depth.

| Apex | Constraint | Maximum depth | Column |
|---|---|---:|---:|
| $\ge3$ | $P\le3$ | 21 | 9,980,818 |
| $\ge3$ | $V\le5$ | 23 | 3,836,876 |
| $\ge3$ | $I\le3$ | 18 | 14,876,283 |
| $\ge2$ | $P\le4$ | 28 | 9,345,466 |
| $\ge2$ | $V\le6$ | 30 | 6,347,394 |
| $\ge2$ | $I\le4$ | 28 | 9,345,466 |

For the more specific route paid at $1,2,k$ only, with the last payment one from four to three, the longest row-two run divisible by four anywhere has length 16. Thus (2) already gives $k\le18$. The actual largest $k$ is **13**. There are 1,139,449 such entrances and 1,571,825 cells including their surviving threes. The deepest is at $(t,x)=(20,43911257)$, from $856773353\to856773367$, with payments $2,1,1$ at $1,2,7$. Among the **83,127** such cells starting at six, the deepest is at $(16,2195742)$, from $35851369\to35851381$, paying units at $1,2,10$. In particular the original date 18 cannot occur here **even if every free turn is changed**, complementing the [rank test on aligned turns](GILBREATH-ALIGNED-LOSS.md).

Run in this directory with Python, NumPy and a C++17 compiler.

~~~sh
python3 -B gilbreath_odd_parent.py
c++ -O3 -std=c++17 gilbreath_surviving_three.cpp -o /tmp/gilbreath-three
/tmp/gilbreath-three 1000000000
~~~

The [prime sweep](gilbreath_surviving_three.cpp) propagates the statistics from the larger parent, adding the smaller parent's amount, date indicator and date weight. Once a whole row is at most one no later positive target above one is possible. Chunks include 512 extra inputs on their right where available and the checker fails if any target survives through this overlap. It reconstructs the displayed extremizers separately backwards.

The [decoder check](gilbreath_odd_parent.py) takes all 335,916 words of lengths 2 through 7 over $0,\ldots,5$. It tests the lower bound on all 201,134 positive endpoints, with 131,990 strict inequalities. It checks equality for zero or one payment, including all 24,314 cases with exactly one payment, and (2) on all 12,114 even-to-odd cases. In 4,416 the straight segment extends strictly beyond the payment. Given just the row-two cut of the two enlarged [484-switch examples](GILBREATH-SINGLE-BRANCH.md) it recovers $(H,k,x_k)=(4,260,131584)$ and $(4,2056,1052672)$ respectively.

**OPEN.** To exclude the four dates in general it would suffice to show that the specified prime cuts never pass the exact one-payment test for a surviving three at an otherwise eligible wall address. A proof excluding four dates would still leave other schedules and higher sources. Normalizing an [even first failure to a three](GILBREATH-TERNARY-STRIP.md) preserves the later path but need not preserve its earlier prime cut.
