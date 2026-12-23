# Attaining the generators 2, 10 and 50 at fixed gap

**PROVED with finite certificates.** Use the reversed final-bit-one
row of [the five-pair lattice](chan-pak-five-terminal-motion.md#2-the-only-extra-prime-in-a-last-win-row-is-five).
At address $x$ let $g(x)$ be its lower-endpoint difference gcd.
Fix $s\in\{2,10,50\}$. Count $x\le X$ with $g(x)=s$ at which two
pairs of nine-vertex terminals, all on **the same exterior**, give
the rectangle
$$
                  N,\quad N+s,\quad N+480x,\quad N+480x+s.
$$
In each pair require the same first and second slot counts and a
third-slot increase of 240. The number of such addresses is
$$
                              \Theta(\log X).
$$
Section 5 gives the three leading constants. This holds both with and
without requiring the four terminals to be strong. The lower bound already uses just two pairs for each $s$.
All resulting hosts are strong. Thus actual attainment is infinite
in every class, yet has density zero even in the full order-nine
library. We do not assert that all multiples of a generator occur
at any one address or that larger terminals have the same obstruction.

Compare the [legal chain construction](chan-pak-legal-swap.md)
for the same three exact steps at other addresses. In the
[determinant construction](chan-pak-recursive-interval.md#8-an-integer-obstruction-from-the-determinant)
the steps occur at almost every address in the **apex height**, which
acquires a factor $A_i$ upon attachment. The present count concerns
the **attached** integer itself within the specified terminal library.

## 1. An exact drift from repeating one word

Put $a=x\bmod2$, $R(0)=0$ and
$R(2q+j)=R(q)+j(q+(q\bmod2))$, where $j=0,1$. The exterior row is
$$
  (S,T,U)=(-1-R(x)-3x-a,\ 3-R(x)+3x,\ 2x).
$$
Each lower triple $(h,k,t)$ gives the height $Sh+Tk+Ut$ and its
upper mate $(h,k,t+240)$ adds $480x$. The difference of two lower
heights has the form
$$
 D(x)=Ax-BR(x)+C+Fa,\qquad
 (A,B,C,F)=\Delta(-3h+3k+2t,\ h+k,\ -h+3k,\ -h).               \tag{1}
$$
Here $\Delta$ means first triple minus second.

Let $T_b(y)=2^d y+b$, where $b$ is a $d$-bit suffix including
possible leading zeros, and let $r$ be its $d$-bit reversal.
The recurrence gives
$$
 R(T_b(y))=R(y)+ry+R(b)+[b\ge 2^{d-1}](y\bmod2).               \tag{2}
$$
Indeed a pair of 1 bits $i<j$ has weight
$2^{j-i-1}+[j=i+1]$. Cross-boundary powers give $ry$ and only
the boundary pair contributes the extra unit. If
$A(2^d-1)=Br$ and $y$ has the parity of $b$, appending $b$
changes $D$ by a constant. All the words below have high bit one.

| $A,B$ | $C,F$ | $d$ | $b$ | $A/B$ | drop $J=D(y)-D(T_b(y))$ |
|---|---|---:|---:|---|---:|
| $-18,-102$ | $-202,26$ |8|180|$3/17$|180|
| $-570,-990$ | $-2290,170$ |10|713|$19/33$|1500|
| $-162,-822$ | $-1946,130$ |68|219816412796187037260|$27/137$|8148|

The first row comes from the lower triples
$(2393,38272,317403)$ and $(2419,38348,317337)$. The second comes
from $(1435,26396,239889)$ and $(1605,27216,239199)$.
The [checker](../04-computation/experiments/chan_pak_five_filling.py)
supplies all eight strong boards. The last row is needed only
for the upper bound.

## 2. Actual representatives and infinite rays

For $z=2^{20n}$, $n\ge0$, take $x=T_b^k(y)$ as follows.

| $D(x)$ | $b$ | $y$ | $k$ | first bit length of $x$ |
|---:|---:|---|---|---:|
| $2$ |180| $32z+6$ | $3+18(z-1)/5$ |30|
| $-10$ |180| $48z+6$ | $6+27(z-1)/5$ |54|
| $-50$ |713| $512z+43$ | $90+2132(z-1)/25$ |910|

Indeed the three values of $R(y)$ are $12z+2$, $18z+4$ and
$424z+34$ by (2). Substitute into (1) and subtract $kJ$.
All repetitions preserve the requisite parity. At $n=0$ the final
$(x,R(x))$ modulo 25 are $(23,9),(4,7),(5,8)$ respectively.
They stay unchanged since $z\equiv1\pmod{25}$, and $k$ changes
by a multiple of five for the first two rows and of two for the
last. On even inputs the byte 180 sends $(y,R)$ modulo 25 to
$(6y+5,R+45y+30)$, whose fifth iterate is the identity.
On odd inputs the ten bits 713 send it to
$(-y+13,R+589y+409)$, an involution modulo 25.
Thus the [gcd criterion](chan-pak-five-terminal-motion.md#2-the-only-extra-prime-in-a-last-win-row-is-five)
gives respectively $2,10,50$. Negative shifts just exchange the pairs.

## 3. A positive density of suitable prefixes

In each row of the last table let $y_0,k_0$ be the starting values
at $z=1$. Use instead $y=2^m v+y_0$ with
$m=1+\operatorname{bitlength}(y_0)$. Impose
$$
                      v\equiv R(v)\equiv0\pmod{4500}.
$$
By (2) the difference $D(y)-D(y_0)$ is divisible by 9000
since $A,B$ are even. Thus
$$
             k=k_0+(D(y)-D(y_0))/J
$$
is an integer with the requisite residue modulo five or two.
The residue test at the end of section 2 still applies. Also
$D(y)-D(y_0)=(2^mA-Br)v-BR(v)$ with $r=50,54,1698$
respectively. The coefficient of $v$ is strictly positive in
all three cases, so $k\asymp v$ for large $v$ by $0\le R(v)\le v$.

Here is an elementary way to make these prefixes at positive
lower density. Let $q=1125$ and choose a period $p\ge4$ with
$2^p\equiv1\pmod q$. Start with any integer word and reserve
a fixed length suffix. Use $q$ positions congruent modulo $p$
as free binary sites to set the integer residue modulo $q$ to zero.
In a separate part of the suffix reserve $q$ disjoint switches,
each consisting of one fixed 1 at site $i$ and a second 1 at
either $i+1$ or $i+1+p$. Separate switches and all other sites
by at least two zeros. Include their initial settings when tuning
the integer residue. A switch from the far position to the near
position adds exactly one to $R$ modulo $q$. All power contributions
are unchanged since no bit crosses another, and the adjacency
bonus occurs only at $i,i+1$. Thus the second residue can also be
made zero.

Finally reserve a still lower string of $q$ copies of 11 at offsets
$2+jp$, $0\le j<q$, separated from the other bits by at least two
zeros. Set either the whole string or none of it. Its contribution
to the integer and its cross term with the prefix vanish modulo $q$
by periodicity. Its internal $R$ is zero modulo $q$ since single
copies contribute equally and all ordered left-right pairs of copies
contribute equally, with $q\mid\binom q2$. Modulo four it contributes
$2q\equiv2$, because distances at least three are invisible.
Since $R$ is even, we can force $R(v)=0\bmod4$ as well, while the
two low zeros force $4\mid v$. All adjustments take a fixed number
of bits and keep the original prefix. This proves the density claim.

The output bit length is $O(v)$, so $v\le c\log X$ suffices for
small fixed $c>0$. The low $m$ bits of $y$ are not those of a
full terminal copy of $b$: they are $38,54,555$ whereas $b$
reduces to $52,52,713$ in these widths. Thus stripping all
trailing copies recovers $y$ and then $v$. This proves the lower
bound without counting repeated constructions.

## 4. Why even the complete library cannot do better

**FINITE-EXACT.** Over the 191,536 unlabeled order-nine tournaments
there are 253 distinct lower triples with a mate at $+240$ and
identical first two readings. For each unordered pair evaluate (1)
and test $D(x)=e$ for $e\in\{\pm2,\pm10,\pm50\}$. No pair has
$A=B=0$. Fix parity $a$ and reject unless
$$
           e-C-a(A+F)\equiv0\pmod{2\gcd(A,B)}
$$
by evenness of $R$. If $B=0$ or $A/B\notin[0,1]$, then
$x\le |e-C-Fa|/\min(|A|,|A-B|)$ by the carry bound.
The largest resulting bound is 32 and the only success in this
case is $x=1$. All remaining coefficient rows are in the first
table. This is a search through actual ordered-path counts,
including nonstrong terminals, not a random model.

**PROVED.** For any one of these rows write $x=T_b^k(y)$ with
all possible terminal copies stripped. Allow $y=0$. The first
append may have a different boundary parity but all later steps
cost exactly $J>0$. Hence if $|D(x)|\le50$, then
$|D(y)|=O(1+k)$. Let $\rho(y)$ be the binary fraction with
the bits of $y$ read from low to high. The pair formula implies
$$
             R(y)=y\rho(y)+O(\log(2+y)).
$$
Indeed multiplying out gives the powers from pairs $i<j$.
The diagonal and lower triangular terms and the adjacency
correction each cost at most a constant per digit. The fraction
$A/B=r/(2^d-1)$ has repeating binary expansion with period the
reversal of $b$. The first $d$ bits of $\rho(y)$ differ from that
word by maximal stripping, padding with zeros when needed.
The distance to $A/B$ is therefore bounded below by its positive
distance to the boundary of that fixed dyadic cell. Thus
$y=O(1+k+\log(2+y))=O(1+k)$. For $x\le X$ there are only
$O(\log X)$ possible $y$. Each $y$ gives at most one $k\ge1$
per signed difference by strict drift, besides the possible
$k=0$. Summing over the finite table proves the claimed upper bound.

**Reproduction.** From the repository root, with nauty installed:

```sh
c++ -O3 -std=c++17 04-computation/experiments/chan_pak_five_catalog.cpp -o /tmp/cp-five
gentourng -q 9 | /tmp/cp-five | python3 -B 04-computation/experiments/chan_pak_five_filling.py
```

The [catalogue](../04-computation/experiments/chan_pak_five_catalog.cpp)
uses subset path counts and two subset convolutions. The Python
checker certifies the eight explicit boards, the three starting
examples and the finite reduction of all slopes.

## 5. Exact asymptotics for the three generators

**PROVED with the finite table below.** Let $A_s(X)$ count the
addresses in the theorem for generator $s$. With natural logarithms,
$$
 \boxed{\displaystyle
  A_2(X)\sim\frac{308}{2329}\log X,\qquad
  A_{10}(X)\sim\frac{308}{11645}\log X,\qquad
  A_{50}(X)\sim\frac{2}{825}\log X .}
$$
The constants apply with or without the strength requirement.
The last row of section 1 is attained by the two strong pairs with
lower triples $(1055,21292,205053)$ and $(1185,21984,204291)$.
Their certificates and the local factors below are in the
[exact residue checker](../04-computation/experiments/chan_pak_five_density.py).
Run `python3 -B 04-computation/experiments/chan_pak_five_density.py`.

### The finite factors

Fix a row of section 1. Put $\alpha=A/B$, $a=b\bmod2$. Write the
maximal stripping as $x=T_b^k(y)$ and ignore $k=0$, which accounts for
only boundedly many hits by section 4. For a signed target $e$ the
required repetition count is fixed by
$$
      Jk=W_e(y)=Ay-BR(y)+C+Fa-B((y\bmod2)-a)-e .                \tag{3}
$$
The correction is exactly the extra adjacency on the first append.
We need this quotient integral and positive, with $g(x)=|e|$.
The local conditions, omitting positivity for now, are periodic in
$(y,R(y))$. The following table gives their limiting conditional
probabilities after fixing **any** low binary suffix of $y$ of
at least two bits. All unlisted signs and sizes have probability zero.

| $d$ | period $p$ on $(x,R(x))\bmod25$ after first append | $e$ | probability $P_{d,e}$ |
|---:|---:|---:|---:|
|8|5|2|$1/15$|
|8|5|$-10$|$1/75$|
|10|2|$-50$|$1/625$|
|68|25|$-2$|$1/679$|
|68|25|10|$1/3395$|

Here is the distribution justification. Take
$M=\operatorname{lcm}(100,pJ/2)=4q$ with $q$ odd.
Since $A,B$ are even, residues of $y,R(y)$ modulo $M$ suffice for
(3) modulo $pJ$. Appending unbiased independent bits acts on the
state space
$(\mathbb Z/M)\times(2\mathbb Z/M)$ by
$$
     (u,v)\mapsto (2u+i,v+i(u+u\bmod2)),\qquad i\in\{0,1\}.
$$
Each state has two predecessors since $i$ is forced and either
preimage of $2u$ gives a unique even second coordinate. The chain is
doubly stochastic. Every state reaches zero by the suffix construction
of section 3 with this odd $q$. Indeed the first coordinates are set
by the separated sites, the short switches correct the second residue
even with a prescribed initial offset, and the last packet corrects
the even residue modulo four. These changes depend only on the state:
one can also represent the initial first residue by an integer word
and carry the difference of the initial second residue from its true
cost as a constant offset. Double stochasticity thus gives irreducibility,
and zero has a loop. The distribution after a long free middle tends
uniformly in the start to the uniform distribution on the state space.

Now append a fixed low suffix. Its two low bits determine $y\bmod4$,
but $y\bmod q$ stays uniform by invertibility of two modulo $q$.
The second coordinate remains independent and uniform on the even
residues, since it is translated by a function of the old first
coordinate. This also proves the conditional limit in any fixed
nondegenerate real interval for $y/L$ as $L\to\infty$. One can
partition the integer interval into long aligned binary blocks of
length $2^{\lfloor(\log_2 L)/2\rfloor}$, losing $o(L)$ endpoints,
then keep the specified low suffix inside each block.

For the finite calculation, fix $y\bmod4$ and enumerate the
$25\cdot50$ allowed $(y,R(y))\bmod100$. For each, test
$j=1,\ldots,p$ appends by (2). Keep $g(T_b^j(y))=|e|$.
The probability that $W_e\equiv Jj\bmod pJ$ given this pair is
zero unless the congruence holds modulo
$G=\gcd(100A,100B,pJ)$, and otherwise it is $G/(pJ)$.
Indeed the remaining uniform lifts have image the subgroup of
multiples of $G$. The tested classes of $k$ are disjoint, with
$j=p$ representing zero modulo $p$. This proves the table by
finite arithmetic for all four initial low-bit choices.

### The real factor

Set $L=\log_2 X$, $u=y/L$, $v=\rho(y)$ with the reversal of
section 4. On bounded intervals of $u$ the counting measures
normalized by $1/L$ converge to $du\,dv$ on $v\in[0,1]$, or
to $P_{d,e}\,du\,dv$ after the local tests. This follows from the
preceding conditional limit on each dyadic interval in $v$, which
just specifies low bits, and approximation by rectangles.
Section 4 bounds $u$ by a fixed constant for every hit.

Maximal stripping excludes the cell
$[r/2^d,(r+1)/2^d)$ containing $\alpha=r/(2^d-1)$.
By (3) and the $O(\log(2+y))$ reversal error,
$$
      k/L=|B|(v-\alpha)u/J+o(1).
$$
The address bound imposes $dk\le L+O(\log L)$, since the
remaining prefix has $O(\log L)$ bits. More precisely
$\log_2 x=dk+O(\log L)$ for $k\ge1$.
Thus the limiting region for a positive repetition count is
$$
       (r+1)/2^d\le v\le1,\qquad
       0<u\le J/(d|B|(v-\alpha)).
$$
Its boundary has zero area and the denominator stays separated from
zero. The area is
$$
 \frac{J}{d|B|}\log\frac{1-\alpha}{(r+1)/2^d-\alpha}
            =\frac{J}{|B|}\log 2 .
$$
Hence each row and sign contributes
$(P_{d,e}J/|B|+o(1))\log X$. Different slopes overlap only at
bounded $x$, since $R(x)/x=\alpha+O(1/x)$ on a hit. At one slope
the sign is fixed by the actual difference and maximal stripping
is unique. Adding coefficients gives
$2/17+2/137$, $2/85+2/685$, and $2/825$, as claimed.
