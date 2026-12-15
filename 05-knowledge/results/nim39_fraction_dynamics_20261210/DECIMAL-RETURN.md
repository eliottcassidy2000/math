# A single Fibonacci carry closes the precision gap for decimal and dyadic widths

**PROVED for the two actual Zeckendorf widths.** Let $D\ge2$ be even. Write $\phi=(1+\sqrt5)/2$, $\alpha=1/\phi$, $h=\lceil\log_\phi D\rceil$. Let $m_*(D)$ be the first number of slots where even the **three absolute endpoint bits** together with both widths modulo $D$ can give the wrong carry vector. Then
$$
                   2h-2\ \le\ m_*(D)\ \le\ 2h+1.                      \tag{1}
$$
In particular $m_*(10^r)=2r\log_\phi 10+O(1)$ and $m_*(2^r)=2r\log_\phi 2+O(1)$. In fact **every decimal power attains the lower bound exactly**, and so does every dyadic power from exponent five on, by the finite-state certificate below. The [earlier dyadic bounds](../../../research/zeckendorf-ferrers-dyadic-width-precision-carry-aliases.md) left a factor of two in this leading constant. The improvement uses a single common addition chosen to cause one carry on exactly one word. It also gives an exact decision procedure using $O(\log D)$ arithmetic operations.

## What is retained in a last digit

Take words on sites $0,\ldots,m-1$, with no adjacent ones. Each occupied site $i$ adds $w_i=(F_{i+2},F_{i+1})$ to the pair $(n,B)$, with $F_0=0,F_1=1$. In the [three-type Ferrers description](../zeckendorf_ferrers_three_carries_and_golden_norm_fibers_20261208.md) let $k_j$ count occupied sites $i\equiv j\bmod3$, $b_j=k_j\bmod2$, and $q_j=\lfloor k_j/2\rfloor$. A collision here means two legal words having equal $(n\bmod D,B\bmod D,b)$ and **different** $q$. It changes at least one pairing $1+q_i+q_j$ in the [guarded test](../../../research/eight-plane-determinant-ferrers-guarded-carry-intersections.md). Beyond twelve sites this is a symbolic observer only. Even at twelve we use just the guarded words, a subset of the independent [marked placements](../../../research/eight-plane-ferrers-node-count-parity-and-line-bank-index.md).

The two widths modulo two give exactly the relative sheet quotient. Indeed
$$
                w_0,w_1,w_2\equiv (1,1),(0,1),(1,0)\pmod2
$$
and the pattern repeats. The three-column map has kernel $\langle111\rangle$. A choice among no mark and one mark of any type has a locally reversible relative read when all four choices are allowed. Consequently once $b$ is given, passing from $D$ odd to $2D$ adds **no information** about any legal word. In particular the two widths modulo ten and the two widths modulo five induce identical partitions at fixed absolute endpoint. For any odd $D$ formula (1) therefore applies with $h=\lceil\log_\phi(2D)\rceil$.

## The single carry

For the upper bound take $N=D F_{h+2}$. The actual companion in the greedy representation is $D F_{h+1}$ by the [width formula](../../../research/zeckendorf-ferrers-dyadic-width-precision-carry-aliases.md), since
$$
       D F_{h+1}-\alpha N=(-1)^{h+2}D\alpha^{h+2}\in(-\alpha^2,\alpha).
$$
The word $W$ fits on $2h$ sites. In fact for $L_h=\phi^h+(-\alpha)^h$ one has $L_h F_{h+2}=F_{2h+2}+(-1)^h$. For odd $h$ use $D\le L_h$, and for even $h$ use $D\le L_h-1$. Thus $N\le F_{2h+2}-1$, exactly the allowed upper end.

Both widths vanish modulo $D$, hence $b(W)$ is $000$ or $111$. In the first case compare $W$ with the empty word. A nonempty word with even counts has a nonzero carry. In the second case let $i$ be the highest occupied site. Add $w_{i-1}$ **to both words**. It gives
$$
  W'=(W\setminus\{i\})\cup\{i+1\},\qquad V'=\{i-1\},
$$
by $w_i+w_{i-1}=w_{i+1}$. Both are legal, since $i$ was highest and the lower sites were separated from it. Their width difference has not changed. The change in their endpoint difference toggles exactly $i-1,i,i+1$ modulo three, killing the $111$ discrepancy. The two endpoints now agree absolutely. But $W'$ has at least three marks and $V'$ only one, hence their carry vectors differ. Only one extra site was used. Here a carry that is invisible to the relative bits is exactly what repairs the remaining absolute discrepancy.

## The lower bound and an exact finite search at arbitrary precision

Use the two real linear forms
$$
                  A(x,y)=x+\alpha y,\qquad E(x,y)=y-\alpha x .
$$
Under $T(x,y)=(x+y,x)$ they scale by $\phi,-\alpha$ respectively, and $w_i=T^i(1,1)$. The alternating geometric sums on the sites show $0\le A(n,B)<\phi^{m+1}$ and $-\alpha^2<E(n,B)<\alpha$. In the first inequality use the highest site and every other site below it. In the second sum the positive and negative terms separately.

Let $\Delta$ denote the width difference of two distinct words agreeing modulo $D$. Put $z=T^{-h}\Delta/D$, a nonzero integral vector. Then
$$
                 |E(z)|<\phi,\qquad |A(z)|<\phi^{m+2-2h}.
$$
If $m\le2h-3$, the absolute product is strictly less than one. But $A(x,y)E(x,y)=\alpha(y^2+xy-x^2)$, so this last estimate alone would not suffice. Instead use the inverse formulas
$$
   x=(A-\alpha E)/(1+\alpha^2),\qquad
   y=(E+\alpha A)/(1+\alpha^2).
$$
The bounds $|A|<\alpha$, $|E|<\phi$ give $|x|,|y|<2$. On these nine pairs the only possibility is zero. In particular $(0,\pm1)$ fails the strict $A$ test and $\pm(1,-1)$ fails the strict $E$ test. This proves (1).

For $m\le2h+1$ the same formulas give $z\in[-6,6]^2$. Try each $\Delta=D T^h z$ with its first coordinate positive. Build two legal words from their low sites up. With $i$ sites already processed, store
$$
 R_i=T^{-i}\bigl(\Delta-\text{difference of the two prefix widths}\bigr).
$$
Appending bits $s,t$ gives $R_{i+1}=T^{-1}(R_i-(s-t)(1,1))$. Reject $|E(R_i)|\ge1$ because the remaining suffixes are legal words in the shifted basis. At fixed $i,\Delta$ only a bounded number of integral states survive. Indeed $A(R_i)$ lies within $\sum_{k\ge1}\phi^{1-k}=\phi^2$ of $\phi^{-i}A(\Delta)$, and $E(R_i)$ lies in a fixed interval. The two previous bits suffice to enforce legality. Store also the XOR of the two endpoint vectors.

To test a different carry vector at termination, let $C=2(2h+1)+1$ and retain the minimum and maximum of $\sum_j(k_j-k'_j)C^j$ for each state. Equal endpoints and a nonzero score are equivalent to different $q$ at equal endpoints, since each count difference has magnitude below $C$. Each update adds the same score increment to all paths taking that transition, so the two extrema suffice. The first width with residual zero, equal endpoints and some nonzero extremum is exactly $m_*$. This proves the operation count with integers of $O(\log D)$ bits. Detection never requires enumerating the exponentially many words.

## A certificate for all decimal places

**PROVED using a finite-state construction.** For every positive $D\equiv10\bmod30$, and for every $D=2^r$ with $r\ge5$, the lower end of (1) is attained. Thus for **all** $r\ge1$,
$$
                  \boxed{m_*(10^r)=2\lceil r\log_\phi10\rceil-2.}      \tag{2}
$$
For the dyadic small cases $D=2,4,8,16$ the exact widths are $4,6,8,11$ respectively by the direct enumeration below. In particular a uniform leading constant alone would miss the small dyadic exceptions.

### Signed words around a center

We construct two legal words on $2h-2$ sites with width difference $D(F_h,F_{h-1})$. It suffices to find signs
$$
 \sum_{i=-h+2}^{h-1}s_i\phi^i=D,\qquad
 s_i\in\{-1,0,1\},\qquad s_i s_{i+1}\ne1,\qquad
 \sum_i s_i\equiv2\pmod4.                                            \tag{3}
$$
Indeed put positive and negative sites into the two words respectively, with translation $i\mapsto i+h-2$. Multiplication by $\phi^{h-1}$ gives their exact $A$-difference $D\phi^{h-1}$, which determines the integral pair since $\alpha$ is irrational. The type differences have equal parity by evenness of $D$ and the relative quotient calculation above. Their sum is even, so all are even. But their sum is two modulo four, hence the carry vectors differ, even in the parity of the **total** carry. This suffices without needing all possible signed representations.

### Regular input and bounded residuals

In both claimed families $L_{h-1}<D<L_h$. The real and Lucas cutoffs differ by less than one, and no Lucas number is divisible by five or by 32, as checked in the 48-term residue cycle below. Greedy subtraction gives a word
$$
                    D=u+\sum_{j=1}^{h-1} d_j L_j
$$
with $d_{h-1}=1$, no adjacent ones among the binary $d_j$, and an extra unit $u\in\{0,1\}$ allowed only when $d_1=1$. Indeed $L_1=1,L_2=3,L_3=4$, and subtracting $L_j$ below $L_{j+1}$ leaves less than $L_{j-1}$ for $j\ge2$. At the end a remainder of two uses $d_1=u=1$.

For each input position $j=h-1,\ldots,1$, try the two signs $s_j,s_{-j}$ together, forcing $s_{-h+1}=0$ since that site is outside the available interval. The Lucas formula $L_j=\phi^j+(-1)^j\phi^{-j}$ gives two residuals starting at zero and updated by
$$
       P\gets\phi P+s_j-d_j,\qquad
       Q\gets\alpha Q+s_{-j}-(-1)^j d_j .
$$
After the final pair, enforce $\phi P+\alpha Q+s_0-u=0$. Unrolling shows that this is precisely the equality in (3). Keep the two immediately preceding signs to enforce adjacency separately on either side and at the center. Keep the running sum of signs modulo four. Prune whenever either coefficient of either residual in the basis $1,\phi$ is outside $\{-1,0,1\}$. This arbitrary small box makes the construction finite. Success **inside** the box proves existence. Failure there need not preclude a representation elsewhere.

### Why one finite closure covers unbounded lengths

The [closure checker](DECIMAL-RETURN-CERT.py) uses exact integer pairs. Multiplication by $\phi$ sends $(p,q)$ to $(q,p+q)$ and multiplication by $\alpha$ sends $(x,y)$ to $(y-x,x)$. For each input prefix keep the full set of surviving states in the small box. Each new digit therefore gives a deterministic transition between finite subsets, including the empty set. The other coordinates are the preceding input digit, the next position $j\bmod48$, and the partial Lucas sum modulo $480$. The Lucas update returns from $(2,1)$ to $(2,1)$ after 48 steps modulo 480, also retaining the parity needed in the update of $Q$.

Start with a leading one in each possible phase, recording the restriction on the first negative sign. At every subsequent phase try every allowed further digit. At phase zero also try the last extra unit and center sign, recording a rejected residue when **no** member of the subset finishes (3). Continuing even at phase zero accounts for all longer words. Every finite input above is a path of this graph. Breadth-first saturation checks every vertex reachable at any length.

**FINITE-EXACT.** Run **python3 -B DECIMAL-RETURN-CERT.py** here. There are 821,832 reachable states, 37,008 upon omitting the Lucas sum residue. The even residues among the rejected words project modulo 30 to
$$
                 \{0,2,6,14,16,18,22,24,28\}.
$$
They miss 10. They also miss all of $32,64,128,256$ modulo 480, a closed doubling cycle. These two exclusions prove the asserted families, since $10^r\equiv10\bmod30$ for every $r\ge1$. The acceptance proof is independent of the threshold search, which imposes neither the small box nor the sign-sum restriction.

## Decimal values

**FINITE-EXACT.** Run **python3 -B DECIMAL-RETURN.py** here. The [checker](DECIMAL-RETURN.py) compares with direct exhaustive search for every even $D=2,4,\ldots,100$. It also tests both widths and all three endpoint bits on all 377 legal twelve-site words.

| Modulus | Occupied reports | Reports with different carries | Maximum number of carry vectors per report |
|---:|---:|---:|---:|
| 2 | 8 | 8 | 11 |
| 5 or 10 | 182 | 110 | 5 |
| 20 | 357 | 14 | 2 |
| 25, 50 or 100 | 377 | 0 | 1 |

Thus at twelve sites an extra digit modulo five on each width already suffices over the decimal last digits, by the Chinese remainder theorem. Among pairs of ordinary suffix lengths applied **equally** to both widths, one decimal place fails and two suffice. The first decimal collision needs only eight sites. Compare $(54,33)$ with $(4,3)$ at endpoint $101$. Their carries are $010$ and $000$. Only $b$ and the two width residues are supplied here, which differs from taking signed combinations of the intersection readings themselves.

**One more decimal digit suffices.** Even without $b$, reveal the tens digit of **either** width together with both units digits. All 377 words are then distinct. Indeed $0\le n\le376$ and $0\le B\le233$. If $n\bmod100$ is given, any positive difference of first widths is 100, 200 or 300. Each of these times $\alpha$ is more than one from the nearest multiple of ten. If $B\bmod100$ is given, its positive differences 100 and 200 are each more than one from the nearest multiple of $10\alpha$, respectively $160\alpha$ and $320\alpha$. All inequalities follow already from $0.618<\alpha<0.6181$. Zero difference of one width forces zero difference of the other by the strip and the units digits. The strict bound $|\Delta B-\alpha\Delta n|<1$ therefore proves both claims. The modulo-ten collision above shows that one additional decimal digit is minimal.

| Decimal places $r$ | 1 | 2 | 3 | 4 | 5 | 6 | 7 | 8 | 9 | 10 | 11 | 12 | 20 | 50 | 100 |
|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| First alias width | 8 | 18 | 28 | 38 | 46 | 56 | 66 | 76 | 86 | 94 | 104 | 114 | 190 | 478 | 956 |

The displayed values illustrate (2). The transfer across all precisions uses closure under the next input digit. A finite run of decimal exponents alone would leave that transfer open.

SHA-256 for the two checkers, in order of proof and direct calculation

~~~text
4cd395d51b4acfd44ca3b37cb3abc4dc9f5e62e11bab26097ec17ebf2355f480  DECIMAL-RETURN-CERT.py
18ce6be1e1b0a3fe738502b75229a82a32f02f3321152b8d426bdc93b2f34811  DECIMAL-RETURN.py
~~~
