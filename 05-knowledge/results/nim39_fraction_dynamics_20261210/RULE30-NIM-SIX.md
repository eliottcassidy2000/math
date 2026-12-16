# Odd distances and six parity tests between Rule 30 doublings

The [clock gap argument](../../../research/rule30-clock-gaps.md) guarantees a separation of 48 beyond the early doublings by a finite test. Here are two all-width constraints on a different scale. An odd separation has to grow at least linearly in the doubling index. Two short even separations require frequent simultaneous cancellations in six specific XORs. These statements are **PROVED**. A bound on the frequency of those cancellations for the actual seed is **OPEN**.

Use black $=1$ and $D_j(t)=x_t(j-t)$ for the single black seed. Work on the settled periodic words of each finite prefix. By [THM-4047, left-front affine monodromy](../../../01-canon/theorems/THM-4047-rule30-left-front-affine-monodromy-clock.md),

$$
 D_{j+2}(t+1)=D_j(t)\oplus(D_{j+1}(t)\vee D_{j+2}(t)).
$$

Write $z_i$ for the zero column whose successor first gives the prefix least period $P=2^i$, whenever this happens. Then $D_{z_i+1}(t+P/2)=1\oplus D_{z_i+1}(t)$. The entire prefix through $z_{i+1}$ has period $P$. There can be additional zeros between these two depths. They do not invalidate any of the arguments below.

## Odd distances need no graph search

Take any zero column $D_z$, a nonzero successor $B=D_{z+1}$ of least period $P$, and any later zero $D_{z+g}$. The successor forces $D_{z+2}=1$, since its update is OR with $B$. If $g=2d+1$ is odd, then

$$
 P\le 2^{d-1},\qquad g\ge 2\log_2P+3.                        \tag{1}
$$

To count rows, write $F_j=D_{z+j}$ and $q=F_{g-1}$. From $F_g=0$ the backward rule

$$
 F_{j-2}(t)=F_j(t+1)\oplus(F_{j-1}(t)\vee F_j(t))
$$

expresses $F_j(t)$ for $j<g$ in terms of $q(t),\ldots,q(t+\lfloor(g-1-j)/2\rfloor)$. In particular the high part $X(t)=(F_2(t),\ldots,F_{g-1}(t))$ uses only $d$ bits. Its first entry $F_2(t)=1$ determines the last bit uniquely. Indeed the latest sample $q(t+d-1)$ enters by the unique path of $d-1$ steps decreasing the depth by two at each step. All other inputs are earlier, so it occurs as a single XOR. This includes $d=1$.

Conversely, given $X(t)$, the sample $F_g(t+d)=0$ determines $B(t)$ by the analogous unique forward path of $d$ steps of size two. Thus $X(t)$ determines $B(t)$ and $X(t+1)$. A periodic orbit of this deterministic map has at most $2^{d-1}$ states, proving (1). In particular **every** later zero of opposite parity to $z_i$ lies at distance at least $2i+3$.

## Even distances have an explicit obstruction to the same proof

For $g=2d$ define the following Nim sum of bits along the even depths

$$
 \phi_{z,g}(t)=\bigoplus_{r=2}^d \big(1\oplus D_{z+2r}(t+r-1)\big).       \tag{2}
$$

Each summand is known from the high part $X(t)$ and the fixed endpoint zero at $t$. With those data fixed, the Boolean derivative of $D_{z+g}(t+d)$ with respect to $B(t)$ is **exactly** (2). Derivative means the XOR of the outputs from the two possible inputs. This calculation uses the ordinary forward rule, allowing the perturbed row to leave the periodic strip.

Indeed the input reaches the odd depth $2r-1$ after $r-1$ ticks by a unique fastest path, with derivative 1. It cannot yet reach the even depth $2r$. One tick later the derivative there equals the previous even derivative at depth $2r-2$, XOR the derivative of the OR term. The latter is $1\oplus F_{2r}(t+r-1)$. At depth two the derivative after one tick is zero because $F_2(t)=1$. This proves (2) by induction.

Suppose $z=z_i$, $g=z_{i+1}-z_i=2d$ and $h=z_{i+2}-z_{i+1}=2e$. Write $P=2^i$. On residues $0\le t<P/2$ let $E_i$ count the dates when all six bits below vanish

$$
\begin{aligned}
 &\phi_{z,g}(t+jP/2) && (j=0,1),\\
 &\phi_{z+g,h}(t+d+jP/2) &&(j=0,1,2,3).
\end{aligned}                                                     \tag{3}
$$

Then

$$
 \boxed{2P\le 2^{g+2h-4}\max(1,4E_i).}                         \tag{4}
$$

For example any $g+2h\le i+4$ requires $E_i\ge 2^{i+3-g-2h}$ simultaneous cancellations. The synchronization of the six tests is essential. Six separate densities do not give the count in (4).

### Proof

At the four dates $s=t+jP/2$, $0\le j<4$, keep the ordered rows from depth $z+2$ through $z+g+h-1$. The omitted inputs $B(s)$ are $B(t)\oplus(j\bmod 2)$, leaving just one unknown bit.

For any even gap $2m$, the backward formula above represents depths $2,\ldots,2m-1$ by at most $m-1$ bits. In the first gap we need only two rows since it has period $P$. In the second we need four high rows, and two additional bits suffice to retain all four samples at depth $z+g+1$ since this column changes to its complement after $P$ ticks. Thus the joint state has at most

$$
 M=2^{2(d-1)+4(e-1)+2}=2^{g+2h-4}
$$

possibilities. The joint state itself has least period $2P$, since it retains that last column of least period $2P$ and all its data have period $2P$.

The derivative for the whole even distance splits as

$$
 \phi_{z,g+h}(s)=\phi_{z,g}(s)\oplus \phi_{z+g,h}(s+d).
$$

The only term dropped in splitting (2) is $1\oplus D_{z+g+2}(s+d)=0$. Thus all six bits are functions of the joint state, computed either directly or as differences of derivatives for the two endpoints. If at least one is nonzero, at some phase $s$ one of the two endpoint derivatives is 1. The prescribed zero there forces $B(s)$ and therefore every omitted input. We have a deterministic successor of the joint state except at dates passing (3).

With no exceptional date, $2P\le M$. Otherwise there are $4E_i$ exceptional dates in one period of length $2P$, since the test is invariant under a shift by $P/2$. Cut that period immediately after each exceptional date. In each piece the states up through the final exceptional state are distinct. A repeat before the end would trap the deterministic evolution in a cycle avoiding the terminating test. Each piece therefore has length at most $M$, proving (4).

**Refinement by finite lookahead.** One can reduce $E_i$ before using (4). At an exceptional joint state try both possible first bits and retain a bit only if it admits $L$ more joint steps, for any fixed $L\ge1$. Each step uses the four phases with inputs $b,1-b,b,1-b$ for a freely chosen $b$, applies the forward recurrence and keeps the two prescribed zero endpoints. The real bit always survives. Count the state as exceptional only when both first bits survive. This test is invariant under cyclic rotation of the four phases and depends only on the joint state. Off the reduced exceptional set the successor is again forced. The same proof gives (4) with this smaller count. Increasing $L$ can only decrease it.

## A sufficient average condition for quadratic logarithmic margins

If either distance at index $i$ is odd, put $E_i=0$ by convention. Define $b_i=\max(0,i-\log_2\max(1,4E_i))$. Equations (1) and (4) give the unconditional bound

$$
 3z_{n+2}\ge\sum_{i=1}^n b_i
$$

whenever $z_{n+2}$ exists, by summing $g_i+2g_{i+1}$ with $g_i=z_{i+1}-z_i$. Thus it suffices that $\sum_{i\le n} b_i\gg n^2$ to force $z_n\gg n^2$. This includes any positive lower density of indices for which either gap is odd or (3) has $E_i=O(2^{(1-\delta)i})$ for a fixed $\delta>0$.

**CONDITIONAL.** Under that average saving, or if there are only finitely many doublings, the single-seed center has

$$
 \begin{array}{ll}
 \text{black} &5L+\Omega((\log a)^2)\le 3a,\\
 \text{white} &L+\Omega((\log a)^2)\le a
 \end{array}
$$

for every constant interval starting at sufficiently large age $a$. To see this, put $c=\lfloor(\lfloor\log_2 a\rfloor-6)/2\rfloor$ and $R=2^c$. Choose $j=\lfloor\eta c^2\rfloor$ with $\eta>0$ small enough that depths through $j+1$ have period $R$. This is possible by the bound on $z_{c+1}$ or by bounded prefix periods. Resets give that period from $(j+1)R$ onward. Since $j+1\le28R$ eventually and $a\ge64R^2$, the [two color interval arguments](../../../research/rule30-clock-gaps.md) apply unchanged and give $5L+3j\le3a+20$ and $L\le a-j+1$, respectively.

The missing estimate concerns one particular orbit. The six-bit condition is necessary for local ambiguity and may overcount it. Even the conditional margins leave the center frequency question open.
