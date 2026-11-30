# Four further one-arc geometries at the exponent-61 midpoint

**PROVED with FINITE-EXACT norm inversions.** Each of the four compressed coefficient rows below excludes the pair $E-1,E+1$, where $E=2^{60}(2^{61}-1)$, in both possible directions, for arbitrary nonempty tournament receivers of arbitrary order. The fourth row has positive discriminant. Its inverse uses a real quadratic unit to turn infinitely many representatives of a norm into a finite search in the tournament cone.

Use the actual profiles $h=H(A)$, $q=Q_2(A)/2$, $k=H(B)$, $r=Q_2(B)/2$ from [the original two-module inverse](FLANKS.md). Write $x=h$, $y=q-h$, $u=k$, $v=r-k$. Then $x,u$ are positive odd integers and $y,v\ge0$. In all four geometries the half gain is $g=xv-2yu$, so $\gcd(x,y)=\gcd(u,v)=1$ for the target $|g|=1$. The midpoint is
\[
 M=p x u+b y u+R x v+s y v .
\]
The first column below specifies the geometry by its compressed coefficients for **twice** the midpoint on $(hk,2yk,2hv,4yv)$. Thus repeated appearances of a row in a metagraph search need only one inverse. Swapping the receiver roles, or reversing which endpoint is called the source, leaves the two-sign exclusion intact.

| Twice-midpoint row | $(p,b,R,s)$ | Discriminant | Divisors at $g=-1,+1$ | Integral cone candidates at $g=-1,+1$ |
|---|---|---:|---:|---:|
| $(18,12,9,8)$ | $(9,12,9,16)$ | $-252$ | 1536, 24 | 22, 0 |
| $(142,102,75,64)$ | $(71,102,75,128)$ | $-9200$ | 64, 32 | 0, 0 |
| $(234,166,85,64)$ | $(117,166,85,128)$ | $-6912$ | 32, 128 | 0, 0 |
| $(586,350,305,178)$ | $(293,350,305,356)$ | $87136$ | 16, 64 | 0, 0 |

The integral column already restricts the left height to odd. In the only nonempty cell, imposing the two tournament profile parity requirements leaves 12, then the modulo-three test leaves four, and the order bound eliminates all four.

## One factorization for both signs and all four rows

Let $L=b+2R$, $Z=M-Rg$, and $\Delta=L^2-8ps$. Direct multiplication gives
\[
 (p x^2+Lxy+2sy^2)(2p u^2+Luv+sv^2)
       =2Z^2+LZg+psg^2=:N.
\]
The left factor $d$ is positive on the physical cone for all four rows, including the indefinite form. Since $p$ is odd and $L$ even, $d$ is odd. For each odd divisor $d$ of $N$, solve the primitive form equation $p x^2+Lxy+2sy^2=d$. Each representation gives at most one second module profile:
\[
             u=\frac{xZ-syg}{d},\qquad v=\frac{g+2yu}{x}.
\]
Retain positive integral $u$ and nonnegative integral $v$. Conversely these formulas solve the original two equalities, as can be checked by substitution or by multiplying the first by $d$. Hence norm inversion has lost no solution in the cone.

The physical filters use only necessary predicates. A nonempty tournament has $h$ odd. Also $q$ is even at every order at least two, by pairing complementary subsets in $Q_2$, and the singleton has $(h,q)=(1,1)$. The slot congruence $2q\equiv(-1)^n h\pmod3$ implies that in a primitive profile neither entry is divisible by three. Finally an order-$n$ receiver must have $n\le\lfloor2q/h\rfloor-1$, $n\le1+\lfloor\log_2 q\rfloor$ and $h\le n!$. Apply all tests to both profiles. [Slot congruence](../chanpak_berggren_divisor_twins_20261123/SQUARE-GAP-LIFT.md) · [Order bounds](FLANKS.md)

## Reducing the indefinite row to a finite cone

For $\Delta<0$ the three primitive forms have only simultaneous sign as proper automorphisms. For $\Delta=87136$ use
\[
 \alpha=2px+Ly+\sqrt{\Delta}\,y,\qquad N(\alpha)=4pd.
\]
After choosing simultaneous sign so $2px+Ly>0$, both real embeddings are positive. Every proper automorphism preserving this component acts by a power of the fundamental positive norm-one unit $\epsilon=(t+w\sqrt{\Delta})/2$. In form coordinates its positive generator is
\[
 A=\begin{pmatrix}(t-Lw)/2&-2sw\\pw&(t+Lw)/2\end{pmatrix}.
\]
Indeed an oriented integral isometry gives $t^2-\Delta w^2=4$ and this matrix, by the primitive form automorphism formula. Here $\Delta$ is divisible by four, and the order has basis $1,\sqrt{\Delta}/2$. The fundamental unit in that basis has coefficients $442152013722987258428228327003455$ and $2995730859144435348680569609644$ and has norm one. The certificate computes the unit, checks the Pell identity and checks the action on the form.

Along a positive orbit, $\alpha$ strictly increases, its conjugate decreases, and $y=(\alpha-\bar\alpha)/(2\sqrt{\Delta})$ crosses zero once. Start at the first representative with $y\ge0$. The test $x>0$ is then equivalent to $\alpha/\bar\alpha<(L+\sqrt{\Delta})/(L-\sqrt{\Delta})$. The ratio grows by $\epsilon^2$ each step. Advance until $x\le0$, and discard the rest. This proves that every admissible vector is tested and that the scan stops.

Run **gp -fq EXTRA.gp** in this directory. The replay checks the factorization product and proves primality of every supplied factor, requests all primitive proper-automorphism classes, and checks both original bilinear equations on every reported solution. Eight positive controls recover known physical profile pairs in the same four geometries, using $(1,1;1,2)$ and $(91,628;5,64)$ with opposite half gains. The exclusion is confined to the four reported midpoint forms and their stated gain. [Certificate](EXTRA.gp) · [Counts](EXTRA.out) · [PARI quadratic-form solver](https://pari.math.u-bordeaux.fr/dochtml/ref-stable/Arithmetic_functions.html#qfbsolve)
