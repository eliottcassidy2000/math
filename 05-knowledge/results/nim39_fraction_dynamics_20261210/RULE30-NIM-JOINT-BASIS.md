# What a missing Rule 30 pivot costs across the four binary tables

**PROVED using [west doubling §§2–5](../../../research/rule30-west-doubling.md) and the finite calculation below.** For the singleton, keep the four original binary observations, their connected start differences, and the original width and length assumptions $d\ge1$, $N\ge98d+322$. Put $m=N-d-3$. With $e=\max_i(r_i-d)$ and $J$ the joint order of the center and its adjacent products,
$$
 \boxed{\min(d,\lceil 7J(m)/4\rceil-5)\le e\le\min(d,2J(N)+5).}       \tag{1}
$$
In particular, at **every** eligible width
$$
                     e\ge\min(d,19\,573\,413).
$$
The earlier guaranteed excess was $4\,194\,303$. The gains come from keeping the joint stream in the computation and charging each lost denominator factor across *all four* observers. The common denominator alone does not say which observer sees it.

At a sufficiently late jump of $J(n)$ the entire interval $n/97\le d\le7n/8-5$ has a full table. Indeed $2J(n)\ge n$ by the cross-product argument of [§2](../../../research/rule30-west-doubling.md#full-rank-in-simultaneous-runs-of-scales), and $m\ge n$. This covers **six** successive dyadic widths and **nine** successive Fibonacci widths. If $F_t<n/97\le F_{t+1}$ then $F_{t+9}=55F_t+34F_{t-1}\le(55+68/3)F_t$ for large $t$. The last dyadic width is less than $64n/97$. Either these runs recur arbitrarily late, or the center eventually obeys a fixed recurrence.

**OPEN.** The calculation cannot exclude an eventual plateau above this threshold. The [symbolic table](RULE30-NIM-SYMBOLIC.md) separates the discrepancy from the recurrence cost exactly, with a different observation and field. The argument here keeps the original observations binary.

## A common rational pair when all four tables miss

Let $C=\sum c_t z^t$, $B=\sum c_tc_{t+1}z^t$, $A=(1+z)C$. Put $\gamma_i=1,1+z,1+z^3,1+z^5$ in order, $D_i^2+\gamma_iD_i=z^2$, $D_i(0)=0$. The zero initial west gives $G_i=A+D_i B$ from strictly exterior observations. If some table has rank $2d$, (1) follows at once. Otherwise use the simultaneous descent and exact vanishing from [west doubling §§4–5](../../../research/rule30-west-doubling.md). There is a **single** reduced binary pair
$$
 C_*=U/S,\quad B_*=V/S,\quad S(0)=U(0)=V(0)=1,\quad \gcd(U,V,S)=1
$$
agreeing through at least lengths $m,m-1$. Every kernel relation for observer $i$ vanishes exactly on $X_i=((1+z)U+D_i V)/S$. Write $P=(1+z)U$, $s=\deg S$, $H=\max(s,\deg P,1+\deg V)\ge J(m)$. Its primitive quadratic relation is obtained by dividing
$$
   (F_i,Q_i,R)=((P+zV)^2+\gamma_i PV,\ \gamma_i VS,\ S^2)
$$
by the monic common gcd $g_i$. Let $h_i=\max(\deg F_i,\deg Q_i,2s)$. Counting polynomial multiples of the primitive triple with degree at most $d$ gives
$$
                       r_i-d\ge h_i-\deg g_i-1.                    \tag{2}
$$

### Finite places

We claim $\sum_i\deg g_i\le s+15$. At an irreducible $\pi\mid S$, $\pi\ne 1+z$, cancellation requires both $P,V$ to be units there. If either vanishes, primitivity and $S(0)=1$ keep the other square nonzero. Two cancellations would require $\pi\mid\gamma_i+\gamma_j$. All these differences have factors only $z$ and $1+z$ since the positive delays differ by two or four. Thus at most one observer spends the multiplicity of $S$ there, plus the multiplicity of its own $\gamma_i$ by the middle component. The total extra degree off $1+z$ is at most $2+4=6$.

At $1+z$ of multiplicity $a\ge1$ in $S$, a unit $V$ precludes cancellation. Otherwise $P$ has order one. For $V$ of order at least two all four $F_i$ have order two. For order one, $P+zV$ has order at least two because the residue field is binary. Then the orders of $F_i$ are $2,3,3,3$. The sum of losses here is at most $\min(8a,11)\le a+9$, using $R$ as well. This is the only shared finite exception.

### Infinity

We claim $\sum_i(2H-h_i)_+\le H-s+1$. If $s=H$ use $R$. Otherwise let $u=\deg P$, $v=1+\deg V$, so $H=\max(u,v)$. If $u=v$ then $PV$ has degree $2H-1$, which cannot cancel a square. Only $\gamma_0$ can lose one degree. If $u\ne v$ the square has degree $2H$. A loss requires a tie with $\gamma_i PV$, hence $i=1+|u-v|$, at most one observer. At a tie $\deg Q_i=s+v+|u-v|\ge s+H$. This proves the claim. Summing (2) now gives $\sum_i(r_i-d)\ge7H-20$, proving (1).

## The exact finite charge for a missed prediction

In the same all-deficient case write $(f_i,q_i,r'_i)=(F_i,Q_i,R)/g_i$. Put
$$
 b_i=\max(\deg f_i,\deg q_i-1,\deg r'_i-1)
      +[1+z\nmid\gcd(q_i,r'_i)],\quad
 t_i=N-\min(N,\operatorname{ord}_z(G_i+X_i)).
$$
Then **$r_i-d=b_i+t_i$**. The starting differences require a multiplier of degree at most $d-1-\max(\deg f_i,\deg q_i-1,\deg r'_i-1)$, divisible by $1+z$ exactly when imposed by the displayed indicator. The primitive residual at $G_i$ is $(G_i+X_i)(q_i+r'_i(G_i+X_i))$. Its second factor is a unit at zero. Consequently the multiplier must also be divisible by $z^{t_i}$, an independent condition. Conversely these conditions give precisely the kernel by undoing the first difference in [equation (5)](../../../research/rule30-west-doubling.md). Counting gives the formula.

Let $M\le N$ be the largest prefix length through which this pair agrees with $C,B$ at lengths $M,M-1$. If $M<N$, at least three observers have $t_i\ge(N-M-5)_+$. Indeed $D_i+D_j$ has order $2+\operatorname{ord}_z(\gamma_i+\gamma_j)\le5$ by subtracting their equations. If two discrepancies vanished through degree $M+5$, their sum would force $B+B_*$ to vanish through degree $M$, then $C+C_*$ through degree $M$, impossible. Thus one observer can hide a late error for longer, while three others must pay. For example (1) in the deficient case strengthens to
$$
              4e\ge 7H-20+3(N-M-5)_+ .
$$
An error beyond the observed sample is unconstrained.

## Exact computation of the joint order

**FINITE-EXACT.** The [packed basis code](rule30_joint_basis.cpp) works over $\mathbf F_2[z]$. At prefix length $m$, keep the module of triples $(S,U,V)$ with $SC+U=0\bmod z^m$, $SB+V=0\bmod z^{m-1}$. Order monomials first by degree with respective shifts $(0,1,1)$, breaking ties by larger column index. Start with the identity basis and impose one discrepancy at a time, center first, then product at the same index. The intermediate stage just after the center gives the desired prefix.

Choose the row of least leading monomial among those with discrepancy one. Add it to all the other rows with discrepancy one, then multiply the chosen row by $z$. This is a basis of the next module. In fact the new equation tests just the constant coefficient of the pivot multiplier after the additions. A pivot always exists since the corresponding unit numerator times the current power of $z$ passes all earlier constraints. The three leading positions stay distinct and unchanged. Hence in every linear combination the largest shifted leading monomial survives. A solution with $S(0)=1$ uses at least one row with that property, so the least shifted degree of such a row is **exactly** $J(m)$.

The code groups 64 successive dates and composes the polynomial row operations by bisection. One date increases the transformation degree by at most one, since the first pivot already has zero second discrepancy at that date. The residual for the right half is the middle block of the product of the left transformation with the input residual. Carryless multiplication uses Karatsuba recursion. The final three relations are checked against both input series, including leading positions, degree sum and denominator constants.

From the repository root on Apple silicon run the following. On x86 replace the architecture flag by `-march=native`. The code also has a portable carryless product.

    d=$(mktemp -d)
    r=05-knowledge/results/nim39_fraction_dynamics_20261210
    c++ -O3 -std=c++17 04-computation/experiments/eight_rule30.cpp -o "$d/center"
    "$d/center" 16777216 "$d/bits"
    c++ -O3 -std=c++17 -mcpu=native "$r/rule30_joint_basis.cpp" -o "$d/basis"
    "$d/basis" "$d/bits" 24
    python3 -B "$r/rule30_joint_cancellation.py"

The first $2^{24}$ bytes of the existing singleton tape used here have SHA-256 `d180372407b47a009f3530a8155f95a0ebe9232318e762962e2fa9fcb5c2984d`. The [cancellation probe](rule30_joint_cancellation.py) separately checks the two place bounds on all 56,174 primitive triples with $U,V,S$ constant terms one, $\deg U,\deg V<6$, $\deg S\le6$. The constant center gives costs $(1,2,4,6)$. The shared exception $(U,V,S)=(1,1+z,1+z^2)$ gives $(2,1,2,4)$ and is an algebra control only.

| Prefix | Joint order | Maximum $\lvert3J(m)-2m\rvert$ through prefix | First attaining |
|---:|---:|---:|---:|
| $2^{20}$ | 699,051 | 20 | 256,210 |
| $2^{22}$ | 2,796,202 | 22 | 2,623,823 |
| $2^{23}$ | 5,592,405 | 23 | 4,820,044 |
| $2^{24}$ | 11,184,810 | 23 | 4,820,044 |

Final degrees are $(11\,184\,811,11\,184\,810,11\,184\,812)$, with denominator constants $(0,1,0)$. For $m\le2^{24}$ we have $3J(m)\ge2m-23$ and $m\ge97d+319$, which forces full rank in (1). Above that prefix use monotonicity in (1). This yields the stated uniform floor.
