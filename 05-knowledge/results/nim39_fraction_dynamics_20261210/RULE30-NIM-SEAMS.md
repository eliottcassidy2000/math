# The exact overlap needed to join dyadic Rule 30 currents

**PROVED.** The [17-by-17 matrix](RULE30-NIM-TABLE.md) used different exponents for its columns. Here we change just one choice. Take neighboring **time translates** of the same column, with enough overlap to recognize a carry. This gives a necessary and sufficient rank test for eventual periodicity. Its overlap is sharp down to one bit for arbitrary binary sequences. For Rule 30 we can force arbitrarily large ranks in explicit bands of scales if the neighbor visible through the OR gate is retained. For the center alone the corresponding step is **OPEN**.

The recent [signed Collatz table overlap](../../../research/collatz-two-table-overlap-reflected-parity-transport.md) suggested keeping the first samples on the other side of the common region. Here the operation is binary addition of a time lag. The first carry is exactly computable from the two overlapping physical currents. Knowing only their ranks loses the boundary values needed to glue them.

## One test per exponent

Let $c_t$ be a sequence of bits or fixed-length binary vectors. Write $h=2^i$, $B_i(t)=c_{t+h}\oplus c_t$, and $U_i=B_i|_{[0,h)}$. For the single-seed center, $U_i(t)$ is exactly the adjacent-collision term in [Rule30NimCurrent.lean](Rule30NimCurrent.lean). Form the binary matrix
$$
   K_{i,r}=(B_i(t+j))_{0\le t<h+r,\ 0\le j\le r},
   \qquad h\ge2r,\quad r\ge1.
$$
Stack the coordinate matrices vertically for vector words. All entries use just $U_i$ and the first $2r$ values of $U_{i+1}$. Indeed the identity
$$
   B_i(t+h)=B_i(t)\oplus B_{i+1}(t)                                 \tag{1}
$$
holds for all $t$, and for $t<2r$ both terms on the right are inside their own collision triangles. Thus these tests can be made entirely with the nonlinear currents at the center.

**Criterion.** The word is eventually periodic iff for some fixed $r$ one has $\operatorname{rank}K_{i,r}\le r$ at every sufficiently large $i$. Equivalently, nonperiodicity requires and suffices that for every $r$, the test has full column rank at arbitrarily large scales.

**Quantitative single-seed result.** Put $a_t(x)$ for the physical Rule 30 bits,
$$
   c_t=a_t(0),\qquad m_t=(1-c_t)a_t(1),\qquad W_t=(c_t,m_t).
$$
For **every** $r\ge1$ and $2^b\ge2r$, at least one
$$
                b\le i\le b+r+1
$$
has $\operatorname{rank}K_{i,r}(W)=r+1$. At that same scale the two individual ranks sum to at least $r+1$. In particular, if the center were periodic with onset $T$ and period $p$, the visible column would have to contribute rank at least $r+1-T-p$ somewhere in every such band. The conclusion also holds with the full right neighbor in place of the visible bit. The visible version states how little extra information is needed in the argument.

## Proof of gluing

Write $S$ for forward shift on one-sided infinite words. Suppose the rank test fails to be full for all $b\le i\le k$. Choose a nonzero column relation at each $i$ and let $d_i\le r$ be its highest nonzero index. It gives a monic recurrence $P_i(S)$ of order $d_i$, common to all coordinates. Extend the first $d_i$ samples using it, obtaining $V_i$. For order zero take the zero word. Then
$$
             V_i(t)=B_i(t)\quad(0\le t<2^i+r+d_i).
$$
This length matters if the last coefficient at index $r$ vanished.

Now $(1+S^h)V_i$ and $V_{i+1}$ agree on at least the first $r+d_i$ dates by (1). Their difference satisfies the monic product recurrence $P_iP_{i+1}$ of order $\le d_i+r$. Thus
$$
                 V_{i+1}=(1+S^h)V_i
$$
as infinite words. Working backwards from $k$, agreement with $B_{i+1}$ for $L$ dates and agreement with $B_i$ on its first $h$ dates give agreement with $B_i$ on $L+h$ dates, by (1). Hence $V_b=B_b$ on at least $2^{k+1}-2^b$ dates.

Let $H=2^b$. Extend the first $H$ letters of the original word by the rule $y(t+H)=y(t)\oplus V_b(t)$. It matches the original through length $2^{k+1}$. The shifts of $V_b$ span dimension at most $r$ **over the binary field**, even for vector words. Consequently its orbit has onset $T$ and period $p$ with $T+p\le2^r$ and $p<2^r$. Indeed a cycle visiting zero has period one, and a nonzero cycle misses zero. Summing the extension rule over two groups of $p$ steps shows that $y$ has period $2Hp$ from $T$. The two groups contribute equally.

If the deficient band is infinite, fix the relation at $b$ and apply the argument for arbitrarily large $k$. This proves eventual periodicity. Conversely for a word of onset $T$ and period $p$ the common recurrence $S^T(1+S^p)$ works on all its differences, so $r=T+p$ suffices.

For the physical pair $W$, a length-$L$ repeat at dates $a<b'$ requires $L\le b'$ by the [left-edge decoder](../../../research/rule30-clock-gaps.md). Briefly the first western column is $c_{t+1}\oplus c_t\oplus m_t$. Continuing the inverse recurrence gives agreement from site 0 through $-L+1$ at the two dates. Site $-b'$ is live only on the later date. Thus a prefix of length $N$ with period $2Hp$ from $T$ has
$$
 N\le 2T+4Hp < 4H\,2^r .
$$
The strict inequality uses $T+p\le2^r$ and $p<2^r$. Taking $k=b+r+1$ contradicts this bound. This is an unconditional rank conclusion about the actual orbit. A large rank confined to $m$ remains possible.

## One fewer date can hide infinitely many changes

**PROVED sharpness for general sequences.** Delete just the last row of each scalar $K_{i,r}$, so the test reads $h+2r-1$ bits. For each $r\ge1$ there is a nonperiodic binary word for which all sufficiently late shortened tests have rank at most $r$.

For $r\ge2$ let $A$ be $r$ ones followed by zeros forever. Let $D$ start with the same $r$ ones and obey $D(t+r)=D(t+1)\oplus D(t)$. These words agree through length $2r-1$ and differ at index $2r-1$. They have recurrences of order $r$. On the finite space of solutions of the recurrence of $D$, the map $F=1+S$ is invertible since the only constant solution is zero. Write its order as $2^a u$ with $u$ odd. For $i\ge a$ choose a positive $l$ such that $u\mid 2^l-1$ (take $l=1$ for $u=1$). Then
$$
  \prod_{j=i+1}^{i+l}(1+S^{2^j})=F^{2^{i+1}(2^l-1)}
$$
acts as the identity on that space.

Choose prescribed words $V_i$ starting at a sufficiently large $i$ with $V_i=A$. The expected next word is $(1+S^{2^i})A=A$. Replace it by $D$. Use the expected transitions until the step out of $i+l$, when the expected word is $D$ by the product formula. Replace it by $A$ and repeat the construction from $i+l+1$. Every $V_i$ has an order-$r$ recurrence. Every transition agrees with the expected word for at least $2r-1$ bits, but infinitely many disagree at the next bit.

Realize these prescriptions by choosing an initial block and recursively setting $c_{h+t}=c_t\oplus V_i(t)$ for $0\le t<h$. This defines the word shell by shell with no conflicts. By (1), $B_i$ agrees with $V_i$ through length $h+2r-1$ and on replacement steps disagrees at the next date. The shortened test therefore has rank at most $r$. If $c$ were eventually periodic, all $B_i$ would share its eventual period and onset. The $V_i$ have a common eventual period and onset too, since only finitely many occur. Agreement through $h$ dates at large scales would extend forever, a contradiction.

For $r=1$ prescribe alternate all-zero and all-one $V_i$. In the first case the length-$(h+1)$ observation is $h$ zeros then a one, and in the second case it is all ones. Both shortened matrices have rank one. The final one in the first case again prevents eventual periodicity.

**Scope.** This is sharpness for this test and for the class of arbitrary words. It does not rule out using extra structure of Rule 30 to spend less overlap. The columns used here are ordinary shifts within one exponent. The original rank question varies the exponent with the shift fixed.

