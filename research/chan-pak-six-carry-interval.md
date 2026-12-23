# The first collision counts an interval, and the Zeckendorf obstruction returns

**PROVED.** In the [corrected two-apex splice](chan-pak-two-apex-23-61.md) the collisions begin at **two** sites. One such pair gives a representation of **every integer** as a normalized signed sum of four ordinary path counts on strong tournaments. The counts are linear in the target size and of the same order in vertices. The representation can be read at both ends. However requiring even **one** row to have no consecutive ones loses a power of the number of distinct outputs at natural width, despite an exponential surplus of input words.

**OPEN.** Four physical counts remain in the formula. Section 4 explains why their common signed value and both digital statistics still leave large freedom. [The one-count inverse with a given suffix](chan-pak-single-prefix-inverse.md) concerns a different direction of inversion.

## 1. The carry that survives the correction

Use the letters $2u_i+v_i$, $a\to b$ and the [three response coefficients](chan-pak-spliced-independent-apices.md). The earlier candidate $023120,200130$ is **REFUTED** as a collision. Its actual gap is $6H(D)$ for any nonempty terminal $D$. Both inputs end in zero. Their second binary rows have values 12 and 6, precisely the missing difference.

The genuine first pair $30,11$ has the same coefficients $(-1,6,0)$. For a common continuation $w$ of length $n$, write
$$ F(x)=\sum_{i=1}^n 2^{i-1}3^{n-i}x_i,\qquad
 D(w)=\tfrac12(c_3(30w)-c_3(11w))=2F(v)-F(u). \tag{1} $$
Indeed the internal terms in either piece cancel in the quadratic formula. The difference of the two prefix binary values is $(2,-1)$. In particular $D$ is the rational-base sum with signed digits $d=2v-u$, taking values $0,2,-1,1$ on letters $0,1,2,3$. The same collision extends under precisely the all-zero continuations at the third coefficient. In fact if $2F(v)=F(u)\ne0$, the last nonzero positions must agree by 3-adic valuation. Dividing off this power of three gives the contradiction $2=1\bmod3$. All-zero continuations preserve the whole triple.

For comparison, the old candidate has third-coordinate difference, after any prefix $s$ and suffix $w$,
$$
 3^n(54V_s+120U_s)+12F(u)-16F(v),
$$
where $U_s,V_s$ are binary. The two pairs of differences in the original six sites are $(27,60)$ in $F$ and $(-8,6)$ in binary. A nonzero prefix dominates the negative term since $F(v)<3^n$. With a zero prefix, equality $3F(u)=4F(v)$ requires the last nonzero in $v$ to be one position earlier than that in $u$. Removing the common power of three gives opposite units modulo three. Thus the $c_3$ agreement occurs only under zero padding, and $c_1$ still differs then.

## 2. All target values at natural width

At each $n\ge1$ the maximal consecutive component containing zero in the image of $D$ is exactly
$$ [1-2^n,\ 3^n-1]\cap\mathbb Z. $$
Append a digit $d$ to obtain $x=3y+2^{n-1}d$. For $x\ge0$ take the unique $d$ in $\{0,1,2\}$ giving divisibility, for $x<0$ take it in $\{-1,0,1\}$. The new integer $y$ lies in $[1-2^{n-1},3^{n-1}-1]$ by the strict inequalities $-2^{n-1}<y<3^{n-1}$. At width zero the remaining value is zero. The two excluded endpoints $3^n,-2^n$ force digits 0 and 1 respectively, reducing to the excluded endpoints one width below. This proves both directions.

For an actual tournament expression use the two order-eight terminals $B_0,B_1$ in the [checker](../04-computation/experiments/chan_pak_six_carry_interval.py). Their $(H,K_2,K_3)$ triples are $(345,5640,44505)$ and $(345,5640,45225)$ by direct subset computation. Let $W_j(s)$ be the ordinary count after splicing $B_j$ onto $s$. Then
$$
 1440D(w)=W_1(30w)-W_0(30w)-W_1(11w)+W_0(11w). \tag{2}
$$
All four boards have $n+12$ vertices and are strong. The second apex reaches the first site, which reaches every later site and both apices via the terminal. Each height is at most a constant times $3^n$ by assignment to three gaps. Thus a prescribed positive $x$ costs $O(x)$ per reading by taking $n=\lceil\log_3(x+1)\rceil$. For negative values reverse the signs if linear cost in $|x|$ is desired.

| $x$ | $w$ | $W_1(30w)$ | $W_0(30w)$ | $W_1(11w)$ | $W_0(11w)$ |
|---:|---|---:|---:|---:|---:|
| 23 | 331 | 6337005 | 6226125 | 4511955 | 4434195 |
| 61 | 3301 | 18538155 | 18221355 | 13488945 | 13259985 |
| 161 | 30011 | 36547065 | 35936505 | 23039415 | 22660695 |
| 427 | 300331 | 131456775 | 129064935 | 98110710 | 96333750 |

There is a simultaneous exact factor-seven version. Append the order-275 $B$ after each $B_j$ and divide the right side by $1440K_3(B)$. Replacing the four copies by $C$ multiplies each count by seven and thus gives $7x$ at unchanged normalization on the **same** word. The terminal factors are fixed constants. This gives every $p,7p$ in a signed projection. No cancellation law identifies the quotient with an ordinary unmarked count.

## 3. The number of distinct values with restricted rows

Let $N_m(n)$ count distinct $D(w)$ at width $n$ when adjacent letters $a,b$ satisfy $a\mathbin{\&}b\mathbin{\&}m=0$. Thus $m=1$ constrains $v$, $m=2$ constrains $u$, and $m=3$ constrains both. These are exact ordinary generating functions starting at width zero.

| $m$ | $\sum_n N_m(n)z^n$ | exponential rate, rounded |
|---:|---|---:|
| 0 | $(1-z)/(1-5z+6z^2)$ | 3 |
| 1 | $(1+2z-3z^2-2z^3)/(1-2z-5z^2+6z^3+4z^4)$ | 2.84224 |
| 2 | $(1+z-2z^2)/(1-3z-z^2+4z^3)$ | 2.86081 |
| 3 | $(1+2z-2z^2)/(1-2z-2z^2+2z^3)$ | 2.48119 |

**Proof with a finite transfer.** Two digit strings give the same value exactly when there are carries
$$ h_0=h_n=0,\qquad d(b_i)-d(a_i)=2h_i-3h_{i-1},\qquad h_i\in\{-1,0,1\}. \tag{3} $$
Telescoping proves sufficiency. For necessity reduce the difference modulo two and peel from the left to obtain integral carries. The terminal carry vanishes by equality. Working backwards, $|h_{i-1}|\le(2|h_i|+3)/3$ proves the bound by integrality.

Count just the lexicographically first word of each value. Store its previous letter masked by $m$, and the set of pairs (masked last letter, carry) of all strictly smaller competing prefixes. Start at zero with no competitors. On input $a$ extend every competitor by each compatible $b$ satisfying (3), and also start new competitors by taking $b<a$ on the tied prefix. A zero-carry competitor with masked bits contained in the current input's masked bits may copy any continuation. Reject immediately in this case. At the end accept iff no zero carry survives. This is exact, since any smaller legal word has a first differing site.

The checker builds the transition matrix by closure from this single initial state, obtaining $2,6,6,7$ live states respectively. For each displayed numerator and denominator it verifies that multiplying the output sequence by the denominator yields the stated numerator through more than the number of states plus the two polynomial degrees. This suffices by the matrix characteristic recurrence on the tail. The rates are the largest real roots of the reversed denominators, isolated respectively in $(2.8422,2.8423),(2.8608,2.8609),(2.4811,2.4812)$ by substitution and monotonicity there and above. These are actual poles, and a nonnegative rational counting series has a positive dominant pole. In particular $N_0(n)=2\cdot3^n-2^n$.

Thus even allowing all widths up to $\lceil 1.04\log_3 X\rceil$ and allowing a choice of which single row is legal, this projection hits only $O(X^\theta)$ values with $\theta=1.04\log_3(2.861)<1$. This excludes almost all prime targets at this width budget. It does not bound the union over arbitrarily large widths or the raw single-count image. In fact at any one width $n\ge2$ an entire residue modulo nine is lost. The class $5\cdot2^{n-2}$ forces the last digit to be 1 modulo three, hence exactly 1. Removing it forces the penultimate digit to be 1 too. These letters are both 3, violating either restriction. No nine consecutive labels survive.

The [comparison behind $e^\pi>\pi^e$](chan-pak-natural-count-actions.md) distinguishes exponential rates at a fixed cost. Here the normalized input rate for one legal row is $\log(2\phi)/\log3>1$, while both output rates are below one on exactly that scale. There is also a direct reversal under the same comparison function $\log r/r$. Both mixed output rates are between $e$ and 3, so the smaller rate wins the crossed-power comparison but loses at every sufficiently large common width. The actual loss is quantified by (3).

## 4. Nim, the Gilbreath wall and the square-sum labels

By parity in (3), the first row XOR difference at site $i$ is exactly $h_{i-1}\bmod2$. Extend the row by zeros with labels starting at one. Put this difference tape through the Gilbreath rule $|a-b|$. On bits this is XOR. The left entry at time $r$ is the XOR over indices $i$ whose set bits are a subset of those in $r$, by $(1+X)^{2^j}=1+X^{2^j}$ in characteristic two. The dependence set is the Sierpinski mask. With $M=2^j-1\ge n$, bit $k<j$ of the change in the first Nim sum equals the XOR of the left readings at $M$ and $M-2^k$. This maps integer carries to actual wall observations and forgets their signs. The [incoming plateau decomposition](euclid-rule30-zero-window-ancestor-and-gilbreath-integer-plateau-tiling.md) likewise retains a separate height for each ancestor. Neither parity observation controls the integer heights on prime gaps.

There are exponentially many legal inputs even at the same projected value, weights and full Nim sums. Toggle $01\leftrightarrow12$ on each of four pairs starting at $1,5,9,13$ in a 16-site block of otherwise zero letters. The digits change from $(0,2)$ to $(2,-1)$, a single carry. Choose any two toggled pairs or their complementary two. Both rows have equal weights between the alternatives. The first row changes at $2,6,10,14$ and the second at all eight pair sites. Each of these sets XORs to zero even after any translation by a multiple of 16. Thus independent choices between these alternatives in $k$ blocks give $2^k$ inputs with identical statistics. The first-row difference on one block is $X^2(1+X^4)(1+X^8)=X^2(1+X)^{12}$ over $\mathbb F_2$, a literal Pascal mask. There is no implication of equality of their ordinary heights.

The square-sum path exists on $1,\ldots,N$ for $N=23$ and every $N\ge25$ by the [Gerbicz construction recorded in OEIS A090461](https://oeis.org/A090461). At each such $N$, choose the interval addresses in section 2 at one common width. This embeds the whole labelled graph into the outputs of (2), preserving all square edges and nonedges. Conversely the missing residue prevents this at any single width with one row constrained and $N\ge9$. A path for the normalized labels gives no path assertion on individual tournament counts. For the additional restrictions imposed by actual $x,7x,y,7y$ labels see the [square-contact classification](chan-pak-square-contact-23.md).

**Reproduction.** Run `python3 -B 04-computation/experiments/chan_pak_six_carry_interval.py`. The [checker](../04-computation/experiments/chan_pak_six_carry_interval.py) tests the interval constructor through width nine, (2) on all words through width five, the value sets by enumeration through width seven, the exact recurrences above and the four-switch examples.
