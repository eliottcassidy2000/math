# Why the triangular reading sees the odd pole chain

**PROVED.** Take the four [marked labels](DECIMAL-SHEETS.md) $1,3,19,37$. Apply the triangular polynomial $F(x)=T_{2x-1}=x(2x-1)$ **after** multiplying them. Its decimal ending merges two choices in every last-letter test. One relative sheet bit repairs all those tests. With no extra bit the required precision jumps straight from three digits to five at **nine slots**. The exceptional collision involves the labels 3 and 19.

This uses the [Chan–Pak decimal calculation](../chanpak_decimal_kernel_20261122/DECIMAL.md) in a new domain. There $F(2^{p-1})$ is the perfect-shaped center. Here the input can also be an odd product or a center input with a placement multiplier. The latter is an arithmetic test, with no assertion of realizing a tournament flip or a perfect number.

## Three matchings of the four labels

Fix all factors except one, with product $t$ prime to ten. Two candidates $u,v$ for the missing factor give the difference
$$
          F(tu)-F(tv)=t(u-v)\big(2t(u+v)-1\big).                    \tag{1}
$$
The last factor is odd and $u-v$ is prime to five. Thus a collision modulo $10^k$ occurs exactly when
$$
 v_2(u-v)\ge k,\qquad 2t(u+v)\equiv1\pmod{5^k}.                    \tag{2}
$$
Here is the entire table. Write $\operatorname{odd}(n)$ for the positive odd part. The first column gives the relative XOR of the two choices in letter notation $d=x+2y$.

| XOR | Pair | $v_2(u-v)$ | $2(u+v)$ | $\operatorname{odd}(u+v)$ |
|---:|---|---:|---:|---:|
| 3 | 1, 37 | 2 | 76 | 19 |
| 3 | 3, 19 | 4 | 44 | 11 |
| 1 | 1, 3 | 1 | 8 | 1 |
| 1 | 19, 37 | 1 | 112 | 7 |
| 2 | 1, 19 | 1 | 40 | 5 |
| 2 | 3, 37 | 1 | 80 | 5 |

The XOR-3 matching is the only one that can survive a second digit. The XOR-2 matching can never collide because of five. The remaining four coefficients $76,44,8,112$ are exactly the four units modulo five in some order. This proves that every context has just one colliding pair. These four pairs form a square with bipartition given by $x$. Thus the **only fixed two-color repair on the letters**, up to complement, is $x$. All four edges are necessary even for one other freely chosen letter, since $t$ then ranges over every unit modulo five. Equivalently read $X=b_1+b_3$ of the entire word and subtract the known context. On the canonical lift this is the intersection with $C_1^++C_3^+$ modulo two, and complementing all three signs leaves it unchanged. Absolute move parity fails on the pair $3,19$.

## Why 19 occurs twice, by two independent tests

Inherit the pole sequence $U_j=1+2\cdot3^j$ and the operation $L(r)=(r+3)/2$ from [the ternary Moore return](TERNARY-POLE-RETURN.md). Keep the root 3 and complete $1,r$ to the arithmetic progression $1,r,2r-1$. This completion is a choice of model. It gives exactly the alphabet $1,3,r,2r-1$ above at $r=19$.

1. **Decimal test.** At $r=U_j$ the residues of $r$ modulo ten cycle through $3,7,9,5$. The four labels give all four units exactly for $j\equiv2\bmod4$. At those indices $r\equiv19\bmod40$ since $3^j\equiv9\bmod20$. Thus the first passing level already gives the least representatives of the full character table. All later passing levels retain the same relative, absolute and last-digit maps. They even have the same six binary valuations in (2). For the largest one use $r-3=2(3^j-1)$ with $j$ twice an odd number and $v_2(9-1)=3$.
2. **Pair-sum test.** The odd parts on the first matching are $r$ and $L(r)$ whenever $r\equiv3\bmod4$. Ask that the next nontrivial odd part, from $r,2r-1$, equal $L^2(r)$. For **any odd integer $r>3$** this equality forces
$$
                 2^a=\frac{4(3r-1)}{r+9}.
$$
The ratio increases from $8/3$ to 12, leaving only 4 and 8. The first forces $r=5$ with nonintegral $L^2(r)$. The second forces $r=19$ and works. Now both odd parts in the forbidden matching are $\operatorname{odd}(r+1)=5=L^3(19)$.

Thus the same factorization that decides which pairs survive gives $19\to11\to7\to5$. The pole at 3 is the fixed input of the construction. The terminal 5 occurs on the two pairs removed by the prime five. The polynomial supplies the sum in (1), the decimal base supplies the two different tests on it. Only the imported tournament result interprets those numbers as pole orders. The calculation does not give a new classification of tournaments.

## The missing four-place threshold

Every positive length admits the context of all unchanged slots. There $F(37)-F(1)=2700$, so at least three decimal places are needed. For three or four places only $3,19$ can survive. Write $t=3^a19^b37^c$. At three places the test on $t$ becomes
$$
                a+74b+47c\equiv46\bmod100.
$$
Indeed 3 has order 100 modulo 125, and raising it to $74,47,46$ gives $19,37,44^{-1}$ respectively. These identities follow by squaring and the order by $3^4-1=80$.

Here is a small proof covering **all eleven remaining marks**. If $a+b+c\le11$, reduction modulo 25 forces $a-b-3c=-4$ or $-29$. The latter gives only $(0,2,9),(1,0,10)$, both giving exponent 71 modulo 100. In the former substitute $b=a+4-3c$. The congruence becomes $a-c\equiv2\bmod4$. Since $a+b+c=2(a-c)+4$ is positive and at most eleven, the sum must be eight. Thus exactly four triples survive
$$
                (a,b,c)=(2+i,6-2i,i),\qquad 0\le i\le3.
$$
Their successive ratio is $3\cdot37/19^2=1-250/361$. It fixes the residue modulo 125 and takes one step of order five on the lifts modulo 625. Exactly the last triple passes the fourth-place test, since $3^5 37^3=12,308,679\equiv554=44^{-1}\bmod625$. Its two outputs end in **4701**. The fifth place always separates by the binary column of the table.

Consequently the minimum uniform precision with one missing letter is **three places for lengths 1 through 8, five for every length from 9 on**. Padding the last witness by unchanged slots proves the lower bound for arbitrarily long words. This is a theorem about the triangular reading with one unknown. The [unique four-digit histogram collision at 0321](DECIMAL-SHEETS.md#exactly-one-four-place-collision-by-hand) concerns a different observation of the raw product with every letter unknown.

**FINITE-EXACT.** For a specified missing letter among twelve, distinguish contexts with a colliding pair from marked words where the actual letter is in that pair. Each such context has exactly two ambiguous completions.

| Places | Context histograms out of 364 with a collision | Marked contexts out of $4^{11}$ with a collision |
|---:|---:|---:|
| 1 | 364 | 4,194,304 |
| 2 | 41 | 702,593 |
| 3 | 4 | 129,360 |
| 4 | 1 | 9,240 |
| 5 | 0 | 0 |

## An exact return law at every decimal precision

Replace $t$ by $2^{p-1}$, for an odd exponent $p\ge k+1$. At precision $k$ the binary component now vanishes, so the component modulo $5^k$ alone must separate the four letters. Since $t\equiv1,4\bmod5$, only the first matching can collide. The bad exponents are exactly the two progressions
$$
      76\cdot 2^{p-1}\equiv1 \quad\text{or}\quad
      44\cdot 2^{p-1}\equiv1\pmod{5^k}.
$$
Each is one odd class modulo $4\cdot5^{k-1}$ since 2 generates the units by $2^4-1=15$. In particular, among odd classes the bad fraction is exactly $5^{1-k}$. Each bad class has just **one** bad lift out of five at the next precision. For $k=1,2,3,4,5$ the two least positive class representatives are $(1,3),(1,3),(81,23),(81,23),(1581,1023)$ respectively, always subject to the lower bound on $p$. No fixed precision suffices across all such odd exponents. No primality restriction is imposed.

Take a second reading of the same placement after an even positive shift $s$ in the exponent. At precision $k$ **every** such test is now injective exactly when
$$
                        2^s\not\equiv1\bmod5^k.
$$
Indeed a particular pair colliding twice would require the same coefficient times both $t$ and $2^s t$ to be one. Conversely if the shift is invisible, take either bad class. Thus $s=2$ repairs the **last digit itself**, and $s=4$ repairs from the second digit on. In the first case this is a direct algebraic inverse
$$
                  F(4x)-16F(x)=12x.
$$
It reads $x$ modulo $5^k$ from the two suffixes. In fact for **arbitrary integers** $x$, $F(x)$ also recovers $x\bmod2^k$ since the cofactor in $F(x)-F(y)$ is odd. Together the two readings are equivalent to $x\bmod10^k$. That gives a return-based alternative to the named intersection. For $x=2^{p-1}u$ it restores the missing letter $u$ from its residue modulo five. It cannot restore the binary part of an arbitrary multiplier erased by $2^{p-1}$.

Run **python3 -B decimal_poles.py** for the table, the two-color test and the progressions through precision six. The proofs above give the unbounded statements.
