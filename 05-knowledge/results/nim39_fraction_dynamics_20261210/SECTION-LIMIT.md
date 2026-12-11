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

## A real coordinate, a dyadic endpoint and the whole parity path after a burn-in

**PROVED.** Let $a$ be uniform on $[0,2^k)\cap\mathbb Z$ and write $w_i=T^i(a)\bmod2$. Fix a burn-in $1\le b\le k$, a leading raw width $0\le r\le k-\lfloor b/2\rfloor$, and endpoint width $t\ge1$. The joint law of
$$
 \left(\left\lfloor 2^r a/2^k\right\rfloor,
          m_b(a),\ (w_i)_{b\le i<k},\ T^k(a)\bmod 2^t\right)
$$
has total variation distance at most $\min(1,C 2^{r+t}/\sqrt b)$ from the product of uniform $r$ bits, $\operatorname{Bin}(b,1/2)$, $k-b$ independent fair bits, and uniform $t$ bits. The marked parity suffix can have unbounded length. The estimate controls the joint law, hence the average conditional distance over the marked word.

To prove this, repeat the real-circle transfer for an arbitrary bounded test of the count at $b$, the following parity suffix, and the endpoint at $k$. A neighboring pair which has absorbed by $b$ agrees in all three arguments. Therefore the adjacent grid variation is at most $2b_b$, where the subscript on $b_i=\Pr_{(0,1)}(\tau>i)$ denotes the survival function. At each recursion both clocks $b,k$ decrement by one. The odd branch adds one to the count mark and leaves the suffix unchanged, just as the even branch leaves both marks unchanged. Prescribe any leading raw cell $v$ with spatial test
$$
    \phi_v=2^{r+t}\mathbf 1_{[v/2^{r+t},(v+1)/2^{r+t})}.
$$
This selects canonical addresses with the given leading bits, with the normalization of a conditional expectation. The mesh condition permits $n=\lfloor b/2\rfloor$ iterations. The earlier geometric error sum is bounded by $C 2^{r+t}/\sqrt b$, using $b_{b-i-1}$ at generation $i<n$. At constant test the full-grid parity word is uniform and independent of its endpoint. The bound is uniform over $v$ and the test, so averaging over the equally sized cells yields the asserted joint TV estimate.

Put $R_k=T^k(a)/3^{m_k(a)}$. The affine identity gives $R_k-a/2^k=u_w/2^k\ge0$, with exact mean $((2/3)^k-2^{-k})/2$ by the offset identity. In particular $R_k$ can replace $a/2^k$ in the limiting real coordinate. For a quantitative bin replacement, the probability a boundary of the $2^r$ equal cells separates them is at most $\mathbb E(R_k-a/2^k)/\eta + 2^r(\eta+2^{-k})$ for each $\eta>0$, by Markov and the uniform raw grid. [Offset mean](EDIT-MASS.md)

**PROVED using the classical simple-walk invariance principle.** The joint limit of the normalized count path $2(m_{\lfloor ks\rfloor}-\lfloor ks\rfloor/2)/\sqrt k$, the real coordinate $R_k$, and the canonical integer $T^k(a)$ viewed in $\mathbb Z_2$ consists of independent standard Brownian motion, uniform measure on $[0,1]$, and Haar measure on $\mathbb Z_2$. Linearly interpolate the count path at its mesh points. Indeed choose $b\to\infty$ with $b=o(\sqrt k)$ and fix $r,t$. The marked data determine the whole path after $b$, and linearly filling its missing initial segment costs $O(b/\sqrt k)$ uniformly. In the product model one can sample the first $b$ bits uniformly subject to the marked binomial count, recovering an ordinary fair-bit path. Its interpolation converges to Brownian motion. The joint TV estimate separates this path from both finite real and dyadic cells. Let $r,t$ tend to infinity to recover the indicated coordinates; both factor spaces are compact. The real normalized intercept and 2-adic intercept here come from the same canonical arithmetic endpoint.

For a Haar address $x$ take $a=x\bmod2^k$. The logarithm of the number $J_h(x)$ of finite raw edits whose parity edits fit in $h$ bits, including zero, differs from $h-m_h(x)\log_2 3$ by $O(\log(h+2))$ almost surely. Thus the centered, diffusively rescaled class-size path through width $k$ has the reflected count-path Brownian limit, **independent of the same real and dyadic endpoints**. In particular its single-width Gaussian is independent in the limit of the rescaled real endpoint and every fixed 2-adic endpoint cylinder, as are the corresponding all-move and two one-sided class-size Gaussians jointly. [Class-size counts, fluctuation normalization and Brownian limit](EDIT-CLASS-SIZE.md)

### More leading real bits can be retained

**PROVED.** Write $\Delta_{k,b,r,t}$ for the joint TV distance in the marked-path statement. With the same hypotheses,
$$
   \Delta_{k,b,r,t}\le \min\!\left(1,C\frac{r+2^t}{\sqrt b}\right).
$$
In addition, whenever $1\le q<b$ and $r\le k-q$,
$$
    \Delta_{k,b,r,t}\le \min\!\left(1,
        C 2^t\sqrt{(q+1)/(b-q)} + 2^{r+t}(2/3)^q\right).
$$
Thus for fixed $t$ and *any* $r=o(b)$, $b\to\infty$, the leading $r$ real bits and the retained parity data approach independence with the dyadic endpoint. Take $q$ a sufficiently large multiple of $r+t+\log(b+1)$, provided $r=o(b)$. This applies to the real normalized endpoint too, since the bin-replacement error above is exponentially small when $r=o(k)$.

For the first inequality, use the same marked transfer with a separate test $H_v$ for each leading raw cell and average the errors over cells. All adjacent variation bounds are supported on the *same* neighbor nonabsorption event, independent of the chosen $H_v$. After $i$ triplings, at every spatial point the averaged multiplier of that event satisfies
$$
  2^{-r}\sum_v|L^i\phi_v-1|
        \le\min(2+2^t3^{-i},\ 2^{r+t}3^{-i}).
$$
Indeed $2^{-r}\sum_v L^i\phi_v=L^i\phi_t$, and the other estimate is the single-interval bound. In the discrete transfer error the shared event can be evaluated on the two adjacent grid pairs at $3x,3x+1$ and $3x+1,3x+2$, with the test multiplier evaluated on their common source cell $x$. The same averaged bound applies there. At generation $j$, integrate it against $i\sim\operatorname{Bin}(j,1/2)$ and use $\mathbb E3^{-i}=(2/3)^j$. Sum the first estimate up to $C(r+t+1)$ generations and the second thereafter. The coefficient sum is $O(r+2^t)$, and each survival probability through generation $\lfloor b/2\rfloor$ is $O(1/\sqrt b)$. The terminal replacement error is at most $2^{r+t}(2/3)^{\lfloor b/2\rfloor}$. If $r+2^t\le\sqrt b$, this is $O(1/\sqrt b)$ after increasing an absolute constant; otherwise the claimed bound is trivial.

For the second inequality compare the whole first $q$ steps at once. Write a full-grid address as $l+2^q x$ with low raw prefix $0\le l<2^q$, parent cell $x\bmod N$, $N=2^{k-q+t}$, and let $v\in[0,1)$ be independent uniform. The leading-cell indicators $\phi_c$ are constant on all these parent cells since $r\le k-q$. The true arithmetic input at time $q$ is $A x+B$ with $A=3^{m_q(l)}$ and $B=T^q(l)\in[0,A)$. The continuous $A$-fold multiplication of $(x+v)/N$ instead samples the arithmetic index $A x+\lfloor A v\rfloor\bmod N$. Conditional on $l,v$ the latter input is uniform on the grid, and the former is its translate by the fixed integer $e=B-\lfloor Av\rfloor$, with $|e|\le3^q$. The two retained counts, later suffixes and endpoints agree if this translation has absorbed by $b-q$. The common initial count mark $m_q(l)$ is added on both sides.

Uniformly for $|e|\le3^q$ and $n\ge1$, the translation survival probability is at most $\min(1,C\sqrt{(q+1)/n})$. To see this, spend $O(q+1)$ physical steps until the normalized offset has bounded fractional moment and the signed slope has expected absolute value $O(\sqrt{q+1})$. Apply the uniform affine passage estimate for the remaining steps, using the trivial bound for small $n$. The survival event is measurable on the initial $n$ raw bits, so the grid estimate at $n=b-q$ is exact. [Uniform affine estimate](EDIT-SCALE.md)

In averaging canonical leading-cell tests, $2^{-r}\sum_c\phi_c$ has supremum $2^t$, giving the first error term. In the ideal comparison $l$ is independent of the uniform real coordinate $(x+v)/N$. Integration transfers the spatial test to $L^{m_q(l)}\phi_c$, and its replacement by constant one costs at most $2^{r+t}\mathbb E3^{-m_q(l)}=2^{r+t}(2/3)^q$. With this replacement the remaining full-grid address is uniform independently of $l$. Its count and parity suffix have the correct full-word law, and its endpoint is independent uniform. Combining the two errors gives the result.

For the Brownian and class-size corollaries one may therefore observe any $r=o(k)$ leading real bits while keeping $t$ fixed. Choose $r=o(b)$ and $b=o(k)$ with $b\to\infty$. The omitted initial count-path segment has maximal scaled deviation $O_{\Pr}(\sqrt{b/k})$ by the simple-walk maximal inequality, both in the original marginal and in the independent product construction. Consequently the bounded-Lipschitz comparison for the path still tends to zero, uniformly when multiplied by any test of the observed leading bits and endpoint bits of modulus at most one.
