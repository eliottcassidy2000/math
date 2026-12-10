# Two same-shape Pollock pairs miss entire prime-power towers

This pushes the [balanced-divisor obstruction](https://github.com/eliottcassidy2000/math/commit/0431e98d) through the exponents divisible by three. Inputs may have index zero.

* For **two icosahedral numbers**, among targets for which $27N-8$ is a power of a prime $p>5$, the only possibilities are $N=1$ with $27N-8=19$, and **$N=13$ with $27N-8=7^3$**.
* For **two octahedral numbers**, no $p^k$ with $p\ge11$ is possible except $19$ itself, using index zero. The small-prime boundary is real: $7^4=O(15)+O(6)$.
* For **tetrahedral/dodecahedral shape** and $p\ge37,\ k\ge2$, put $u=p^j$. Every representation forces $k=3j$ and is given by the single Pell condition $3v^2-2u^2=1$, with depressed indices $u\pm v$. For each dodecahedral summand its chosen index coordinate must also be $2\bmod3$. Conversely those conditions give the representation, so the Pell reduction here is exact. For instance $109^3=T(197)+T(19)$, also $T(197)+D(7)$.

These are obstructions for pairs of specified shapes, not a disproof of the Pollock assertions about more summands.

## Icosahedral: Lucas indices force the base prime

Write $x=3a-1,\ y=3b-1$, $s=x+y$, $d=|x-y|$ and $P=27N-8=p^k$. Then
\[
         8P=s(5s^2+15d^2+12),\quad d\le s+2,\quad
         s\equiv1\pmod3,\ d\equiv0\pmod3.
\]
Equivalently $2P=s[5(s^2-3xy)+3]$, so at a positive represented target $s=A p^j$ with $A=1,2$. If $j=0$, the congruence gives $s=1$, which is $N=1$. For $j\ge1$ put $u=p^j\ge7$. If $A=1$, then
\[
  8p^{k-3j}=5+15(d/u)^2+12/u^2 .
\]
The right side divided by 8 lies strictly between $1/p$ and $p$ by $d\le u+2$, so $k=3j$ and $u^2-5d^2=4$. Necessarily $u\equiv7\bmod9$: since $P=u^3\equiv19\bmod27$, checking the units modulo nine gives only that class.

The positive solutions of $u^2-5d^2=4$ are the even-index Lucas/Fibonacci pairs $(L_{2m},F_{2m})$. For a direct descent, when $d>0$ multiply $(u+d\sqrt5)/2$ by $(3-\sqrt5)/2$. The new coordinates are integral (the old two have the same parity), the new $u$ is positive, and the new $d=(3d-u)/2$ lies in $[0,d)$; at the end $(u,d)=(2,0)$. The inverse recurrence has trace 3. The residues of $u_m=L_{2m}$ modulo nine repeat as
\[
                   2,3,7,0,2,6,7,6,2,0,7,3 .
\]
Thus $u\equiv7\bmod9$ forces $m\equiv2\bmod4$, i.e. $u=L_{4b}$ with $b$ odd. Put $\beta=(7+3\sqrt5)/2$. Then $L_{4b}=\beta^b+\beta^{-b}$ is divisible by 7 because $b$ is odd and $\beta+\beta^{-1}=7$; this is also immediate from the integer trace recurrence modulo 7. Therefore $p=7$. In the unramified 7-adic quadratic field, $\beta$ is a unit and $\beta^2+1=7\beta$. The odd-power lifting identity gives $v_7(L_{4b})=1+v_7(b)$ (apply the usual binomial valuation step to $-\beta^2\equiv1\bmod7$). A pure power of 7 would consequently satisfy $L_{4b}\le7b$, whereas for $b>1$ we have $L_{4b}>6^b>7b$. Hence $b=1$, giving $u=7,d=3$, and indices 2 and 1.

If $A=2$, the scale equation instead reads $4p^{k-3j}=20+15(d/u)^2+12/u^2$, with $d\le2u+2$. Its right side divided by 4 lies between 5 and 25, so the exponent is 1. Thus $15d^2=(4p-20)u^2-12$. This implies $p\equiv2\bmod3$ and hence $p\ge11$; with this improved lower bound on $u$ the same scale bound is below 23. Only 11 and 17 remain, but reducing the equation mod $p$ requires $-5$ to be a square, false at both.

## Octahedral and tetrahedral scales

For octahedra the exact identity is $3P=s[(s^2+3d^2)/2+1]$, with $d\le s$. Write $s=A u$, $A\mid3$, $u=p^j$. If $j=0$ the small cases are already in the linked prime list (and are below $p^2$ for $p\ge11$). For $j\ge1$ and $A=1$, $p^{k-3j}$ is between $1/6$ and 1, excluding every power at $p\ge7$. For $A=3$ it lies between $9/2$ and $18+u^{-2}$, excluding $p\ge19$. At 11, 13, 17 the exponent must be 1, yielding $3d^2=(2p-9)u^2-2$. Reduction mod 3 requires $p\equiv1\bmod3$, leaving just 13, but reduction mod 13 asks for $-6$ to be a square. This excludes the remaining cases with $p\ge11$.

For the tetrahedral shape $6P=s[(s^2+3d^2)/4-1]$ and $d\le s+2$. Take $s=A u$, $A\mid6$. At $p\ge37,\ k\ge2$, the small $j=0$ cases are below $p^2$, and $u\ge37$ gives
\[
 \frac{A^3}{24}-\frac{A}{6u^2}
    \le p^{k-3j}
    \le\frac{A^3}{6}+\frac{A^2}{2u}+\frac{A}{3u^2}.
\]
The lower bound exceeds $1/p$ and the upper bound is below $p$. Hence $k=3j$ and $3d^2=(24/A-A^2)u^2+4$. The choice $A=1$ contradicts $d\le u+2$, and $A=3,6$ give negative right sides. Thus $A=2$ and $d=2v$, giving $3v^2-2u^2=1$ as stated. The reconstructed coordinates $u\pm v$ are positive; the original factor identity proves sufficiency with the stipulated dodecahedral congruences.
