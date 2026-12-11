# High Collatz sections approach a binomial slope and a uniform intercept

**PROVED.** Write $T(2x)=x$, $T(2x+1)=3x+2$ and let $m_k(a)$ count odd inputs in the first $k$ steps. Pick a canonical raw prefix $a$ uniformly among the ordinary integers $0\le a<2^k$. Its affine section is
$$
           T^k(a+2^kz)=3^{m_k(a)}z+T^k(a).
$$
For an absolute constant $C$, all $k\ge1$ and all $t\ge1$,
$$
 d_{\rm TV}\!\left(\mathcal L(m_k(a),T^k(a)\bmod 2^t),
           \operatorname{Bin}(k,1/2)\otimes U_{2^t}\right)
          \le \min(1,C 2^t/\sqrt k).
$$
Here $U_q$ is uniform on the residues modulo $q$. The estimate retains the entire integer odd count. The canonical representatives fix their high raw tail to zero, so Haar independence of the future does not directly give this claim.

**PROVED.** Write $B_{k,t}$ for one resampled XOR edit on $d=2^ku$ modulo $2^{k+t}$, with odd $u\bmod 2^t$, and let $\Pi_t$ be uniform on these $2^{t-1}$ labels. Uniformly in every initial label,
$$
 d_{\rm TV}(B_{k,t}(u,\cdot),\Pi_t)\le \min(1,C'2^t/\sqrt{k}).
$$
In particular all relative bits mix in **one step** for $2^t=o(\sqrt k)$. The centered operator has norm at most $C''2^t/\sqrt k$ on every $\ell^p$, $1\le p\le\infty$, with the same constant for all dimensions. The full affine-section parameters $(3^{m_k(a)}\bmod2^t,T^k(a)\bmod2^t)$ mix to uniform on $\langle3\rangle\times\mathbb Z/2^t$ **if and only if** $2^t=o(\sqrt{k})$ along any sequence $k\to\infty$. This converse uses the slope observable, which the output XOR can discard. The optimal one-step range for the edit kernel itself remains open. [Finite shells](EDIT-SHELLS.md) · [Bounds at fixed absolute conductor](WAVELET-LIMIT.md)

## Neighbor absorption controls local variation

Fix a test $H(j,b)$ of modulus at most one on integer counts and residues $b\bmod2^t$. On the grid of size $N=2^{k+t}$ set
$$
   F_{k,j}(x)=H(j+m_k(x),T^k(x)\bmod2^t),\qquad
   G_{k,j}(u)=F_{k,j}(\lfloor Nu\rfloor),\quad u\in\mathbb R/\mathbb Z .
$$
The grid is periodic since raising $x$ by $N$ leaves $m_k$ unchanged and changes its endpoint by a multiple of $2^t$. For $x,x+1$ the affine pair chain starts at translation one. If it absorbs by time $k$, both endpoints and both odd counts agree. This event depends only on the first $k$ raw bits. Consequently
$$
 N^{-1}\sum_{x\bmod N}|F_{k,j}(x+1)-F_{k,j}(x)|\le 2b_k,
 \qquad b_k=\Pr_{(0,1)}(\tau>k)\ll (k+1)^{-1/2}.
$$
This holds across the grid wraparound by periodicity and is uniform in $t,j,H$. [Sharp affine merge-time bound](AFFINE-MERGE-TIME.md)

## The tripling transfer on a real circle

Write $D_k(\phi,j)=\int_0^1 G_{k,j}(u)\phi(u)\,du$, and let $L\phi(v)=\tfrac13\sum_{i=0}^2\phi((v+i)/3)$. For any $\phi$ constant on the $N$ equal mesh intervals,
$$
 D_{k+1}(\phi,j)=\tfrac12D_k(\phi,j)+\tfrac12D_k(L\phi,j+1)
                   +\mathcal E_{k,j}(\phi),\qquad
 |\mathcal E_{k,j}(\phi)|\le b_k\|\phi-c\|_\infty
$$
for every constant $c$. Indeed the exact discrete recursion reads $F_{k+1,j}(2x)=F_{k,j}(x)$ and $F_{k+1,j}(2x+1)=F_{k,j+1}(3x+2)$. On the full parent cell the real tripling in $D_k(L\phi,j+1)$ instead averages the three entries at $3x,3x+1,3x+2$. Their average differs from the last entry in absolute value by at most one third of the sum of one adjacent variation at $3x$ and two at $3x+1$. After averaging over $x$ and including the factor $1/2$ the bound follows from the preceding inequality and invertibility of 3 modulo $N$. The error vanishes for a constant test because each of $3x,3x+1,3x+2$ is uniformly distributed on the grid.

For $\phi_t=2^t\mathbf 1_{[0,2^{-t})}$ and integer $i\ge0$, the equally spaced $3^i$ preimages in $L^i\phi_t$ meet the indicated interval a number of times within one of $3^i2^{-t}$. Hence $\|L^i\phi_t-1\|_\infty\le 2^t3^{-i}$. All iterates of $L$ map $2^t$-mesh step functions to $2^t$-mesh step functions, since the jump points are multiplied by 3 modulo one. They are legitimate tests down to $k=0$.

Iterate the transfer for $n=\lfloor k/2\rfloor$ levels. After $r$ expansions the term weights are those of $I_r\sim\operatorname{Bin}(r,1/2)$, the count-shift is $I_r$, and the spatial test is $L^{I_r}\phi_t$. The sum of absolute errors at that generation is at most
$$
           2^t b_{k-r-1}\,\mathbb E[3^{-I_r}]
                =2^t b_{k-r-1}(2/3)^r .
$$
Replacing the final spatial tests by 1 costs at most $2^t(2/3)^n$. The constant-test recursion is exact, so the resulting sum is $D_k(1,0)$. On its full grid, decompose $x=a+2^kz$. The low word of parities permutes the $2^k$ prefixes $a$, and uniform $z\bmod2^t$ makes the endpoint uniform conditionally on each $a$ by the odd affine slope. Thus $D_k(1,0)$ is exactly the independent binomial and uniform expectation. Meanwhile $D_k(\phi_t,0)$ is exactly the expectation on canonical raw prefixes. Summing the geometric error bound and testing events proves the first theorem. The argument also applies to any translated interval of the same length aligned with this mesh.

## Slopes, signs and uniform output differences

Let $M$ be the order of $3\bmod 2^t$. For $t\ge3$, $M=2^{t-2}$ by $v_2(3^{2^r}-1)=r+2$ for $r\ge1$. The identity follows from $3^2-1=8$ and repeated squaring. For $t=1,2$ use respectively $M=1,2$. The Fourier coefficient at $l\bmod M$ of a binomial count on this group is $((1+e^{2\pi i l/M})/2)^k$. Fourier inversion bounds its total variation from uniform by
$$
 \tfrac12\sum_{l=1}^{M-1}|\cos(\pi l/M)|^k
       \le C e^{-ck/M^2}\qquad(k\ge M^2),
$$
by $|\cos(\pi l/M)|\le\exp(-c\min(l,M-l)^2/M^2)$ and summing the Gaussian series. Combining the joint-prefix bound with this finite-group bound shows that $(A,b)=(3^{m_k(a)},T^k(a))\bmod2^t$ is within $O(2^t/\sqrt k)$ of independent uniform coordinates on $\langle3\rangle\times\mathbb Z/2^t$. For $k<M^2$ use the trivial bound one. Conversely the canonical prefix's odd count already has exactly the binomial law because $Q_k$ is a permutation. Testing its slope with the first group character gives joint TV at least $\tfrac12 |\cos(\pi/M)|^k$ for $M\ge2$. On any subsequence $2^t\ge \epsilon\sqrt k$ with $k\to\infty$, this stays bounded below by a positive constant depending on $\epsilon$. This proves the claimed threshold for section parameters.

Conditioning on $a$, the output units of the shell edit are the XOR of $Q_t(Az+b)$ and $Q_t(A(z\oplus u)+b)$, with $z$ uniform mod $2^t$. In the independent uniform section model, $Az+b$ is uniform independently of $(A,z)$. The odd difference $\Delta=(z\oplus u)-z$ has a symmetric distribution under sign since $z\mapsto z\oplus u$ is an involution. For $t\ge3$ the two cosets $\langle3\rangle$ and $-\langle3\rangle$ partition all odd units, as $-1$ is absent already mod 8. Multiplying $\Delta$ by independent uniform $A$ consequently gives the uniform law on all odd residues. At $t=1,2$ the powers of 3 already exhaust the units. Therefore the two arithmetic inputs form a uniform ordered pair of opposite parity. The parity-preserving permutation $Q_t$ carries this law to itself, and its output XOR is uniform on the odd labels. Total variation decreases under sampling and projection, proving the edit bound. For each fixed $(A,b)$ the derivative matrix on odd units is doubly stochastic. Indeed choosing $u$ uniformly makes $z,z\oplus u$ a uniform opposite-parity pair, and the permutation $z\mapsto Q_t(Az+b)$ preserves the relation of opposite parity. Each component matrix is thus a contraction on every $\ell^p$. Averaging against the signed difference of the two laws of $(A,b)$ bounds the operator norm of $B_{k,t}-\Pi_t$ by twice their TV distance. In particular after $n$ steps point-mass TV is at most $\min(1,(C''2^t/\sqrt{k})^n)$, using $B_{k,t}^n-\Pi_t=(B_{k,t}-\Pi_t)^n$.

## Every two-state shell contributes a distinct eigenvalue tending to zero

At $t=2$ the nonconstant eigenvalue is
$$
       \lambda_k=2^{-k}\sum_{0\le a<2^k}(-1)^{m_k(a)+T^k(a)} .
$$
The identity follows from $Q_2=\mathrm{id}$ and the affine-section calculation. [Two-state shell calculation](WAVELET-LIMIT.md)

**PROVED.** For every $k\ge2$ the reduced denominator of $\lambda_k$ is exactly $2^{k-1}$, and $|\lambda_k|\ll k^{-1/2}$. In particular these are infinitely many distinct nonzero eigenvalues accumulating at zero. Projection to the lowest two relative bits gives a lower bound $|\lambda_k|^n/2$ on the TV distance after $n$ steps from any point mass on any finer shell of valuation $k$.

To prove the denominator, write $q(a)=Q_k(a)$, $t(a)=T^k(a)\bmod 2$ and $h(a)=(-1)^{\mathrm{wt}(q(a))+t(a)}$. The parity of the number of negative $h(a)$ equals $\sum_a t(a)\bmod2$, because the words $q(a)$ form a permutation and their total weight $k2^{k-1}$ is even. The full parity permutation $Q_{k+1}$ acts on the two children of each prefix $a$ by swapping them exactly when $t(a)=1$. Its sign is therefore $(-1)^{\sum_a t(a)}$, since permuting pairs introduces even sign. Another decomposition uses the invariant parity subsets. On evens it acts as $Q_k$, on odds as $Q_k\circ(x\mapsto3x+2)$. Hence its sign equals that of $x\mapsto3x+2\bmod2^k$. Translation by 2 on $2^k$ points is even; multiplication by 3 splits into the two parity blocks $x\mapsto3x$ and $x\mapsto3x+1\bmod2^{k-1}$. Their joint sign is the sign of translation by 1 modulo $2^{k-1}$, which is odd for $k\ge2$. Thus the number of negative $h(a)$ is odd, giving $\sum h(a)\equiv2\pmod4$. The decay follows from the section bound with $t=1$ and the binomial times fair-sign test $H(m,b)=(-1)^{m+b}$. The size and long-term sign of the numerator remain open.

There is also a direct comparison across consecutive $k$. Let $g_k(x)=(-1)^{m_k(x)}$ on its natural $2^k$ grid and take the spatial test $r=1$ on the lower half of the circle, $-1$ on the upper. The integral of its profile against $r$ equals $\lambda_{k-1}$, because $m_k(a+2^{k-1})$ and $m_k(a)$ differ in parity for every $a<2^{k-1}$. Here $Lr=r/3$. The marked transfer with $H(m)=(-1)^m$ thus gives $|\lambda_k-\lambda_{k-1}/3|\le b_k$ for $k\ge1$. It isolates the signed adjacent-prefix discrepancy which can reverse the sign.
