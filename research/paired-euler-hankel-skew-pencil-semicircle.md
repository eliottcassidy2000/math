# Two Euler-characteristic Hankel matrices: a uniform skew pencil and a semicircle law

**Status.** A theorem on positive weights. The application to Toshiyuki Akita, *Euler Characteristics of Out(F_n) and Aut(F_n)*, hexagon:2701.00706v1, depends on the manuscript's moment identity (4.4) and differentiable bounds in Lemma 6.2. Those claims are preliminary, not independently certified here. We use the integration-by-parts idea of §6.4, but compare the two **same-index** determinants, not either determinant to its own leading term.

Write $m_j=\int_0^\infty y^{j+\delta-1}e^{-y}F(y)\,dy$, $c_j=jm_j$ for sufficiently large $j$. Assume $F>0$ is $C^2$, $\beta=yF'/F$ bounded, and $y\beta'(y)=O(1/\log^2 y)$ at infinity. For the proposed $m_j=-\chi_{\rm orb}(\mathrm{Out}(F_{j+1}))$, $c_j=\chi_{\rm orb}(\mathrm{Aut}(F_{j+1}))$ take $\delta=-1/2$, $F=F_m/\sqrt{2\pi}$ in the paper's notation.

Use indices $0\le i,j<k$ and put
$$M_{ij}=m_{n+i+j},\qquad C_{ij}=c_{n+i+j},\qquad S_{ij}=(i-j)M_{ij}.$$
Let $b=\delta+\beta(n)$, $a=n+b$, $u=k/n$. Fix finite $A,Z$. Uniformly for $1\le k\le An$, real $|z|\le Z$ and large $n$,
$$\boxed{\displaystyle \log\frac{\det(C+zS)}{\det M}=\log P_k(z)+O_{A,Z}\left(\frac{k}{n\log^2 n}\right)}$$
where
$$P_0=1,\quad P_1=n,\quad P_{j+1}=(n+2j)P_j-(1-z^2)j(a+j-1)P_{j-1}.$$
In particular, writing $(n)_k$ for the rising factorial,
$$\boxed{\displaystyle \log\frac{\det C}{(n)_k\det M}
=b[\log(1+u)-u]+O_A\left(\frac{k}{n\log^2 n}+\frac{k}{n^2}\right).}$$
For Akita's weight $b=-1/2-2/\log n+O((1+\log\log n)/\log^2 n)$. At $k/n\to\tau>0$ the ratio tends to $\sqrt{e^\tau/(1+\tau)}$, not one. Against the larger product $\prod_{j<k}(n+2j)$ the ratio tends instead to $e^{-t^2/2}$ when $k/\sqrt n\to t$ (expand the log of the product ratio). Thus the paired loss has a different transition from $n^{1/3}$ for individual determinants.

## Proof via the derivative in the first Gram basis

Use orthonormal polynomials $p_j$ with positive leading coefficient for $w=y^{n+\delta-1}e^{-y}F(y)$. All integrations below have zero endpoint terms since bounded $\beta$ gives at most polynomial factors at either end, and $n$ is large. Use primes for derivatives. The same triangular congruence turning $M$ into $I$ sends $C,S$ to
$$C_*=nI+L+L^T=X-\delta I-B,\qquad S_*=L-L^T,$$
where $L_{ij}=\langle yp'_i,p_j\rangle$ is lower triangular with diagonal $i$, $X$ compresses multiplication by $y$, and $B$ compresses $\beta$. This follows by integrating $(yp_i p_j w)'$. In particular $C_*$ has **exact** diagonal $n+2j$ and $S_*$ copies its lower off-diagonal and negates the upper.

Write $X_{jj}=d_j$, $X_{j,j-1}=r_j>0$, all farther entries zero by orthogonality. Then
$$d_j=n+\delta+2j+B_{jj},\qquad r_j^2=\sum_{i<j} d_i+r_j B_{j,j-1}.$$
Indeed the subleading coefficient of the monic degree-$j$ polynomial is $-\sum_{i<j}d_i$ by the three-term recurrence. Thus $L_{j,j-1}=(\sum_{i<j}d_i)/r_j$, giving the second identity.

For $\nu_j(g)=\int gp_j^2w$, integration of $(p_j^2 w)'$ gives $\nu_j((n+\delta-1+\beta)/y)=1$. Hence $\nu_j(n/y+y/n)=O_A(1)$ by the diagonal identity. Put $\eta=(\log n)^{-2}$. Above $\sqrt n$, $|\beta(y)-\beta(n)|\ll\eta|\log(y/n)|$. Below it the mass is $O(n^{-1/2})$. Since $\log^2 v\ll v+1/v$,
$$\nu_j((\beta-\beta(n))^2)=O_A(\eta^2),\qquad \|B-\beta(n)I\|_F=O_A(\sqrt k\,\eta)$$
by Bessel's inequality. In particular every error entry is $O_A(\eta)$. The recurrence gives $|r_j^2-j(a+j-1)|\ll_A(j+r_j)\eta$. Dividing by the sum of the two positive roots yields $r_j=\sqrt{j(a+j-1)}+O_A(\eta)$.

Let $G$ have diagonal $n+2j$ and adjacent entries $\sqrt{j(a+j-1)}$, and $K$ be its signed off-diagonal version, positive below. Thus both differences $C_*-G,S_*-K$ have Frobenius norm $O_A(\sqrt k\,\eta)$, so trace norm $O_A(k\eta)$. Row bounds give $G\ge c_A n I$: after division by $n$, the lower bound tends uniformly to $(\sqrt{1+x}-\sqrt x)^2$ for $x=j/n\in[0,A]$. The same lower bound with a smaller constant holds on the symmetric part of the entire segment joining $G+zK$ to $C_*+zS_*$. Therefore the inverses have norm $O_A(1/n)$, determinants are positive, and integrating the trace derivative of log det gives the asserted error. Expanding the tridiagonal determinant gives $P_k$.

At $z=0$ the recurrence yields
$$\sum_{k\ge0}P_k(0)t^k/k!=(1-t)^{-a}\exp(-bt/(1-t)).$$
Consequently $P_k(0)/(a)_k=\sum_{l=0}^k (-b)^l k^{\underline l}/[l!(a)_l]$ with falling numerator. This is $e^{-bu}+O_A(k/n^2)$: for $l\ge2$ replacing the falling product by $k^l$ costs at most $\binom l2 k^{l-1}$ even with the zero extension for $l>k$. Comparing $(a)_l$ with $n^l$ by telescoping reciprocal factors costs $O_A(l(l+1)2^l n^{-l-1})$, summable with the factorial. Finally $\log((a)_k/(n)_k)=b\log(1+u)+O_A(k/n^2)$. This proves the second formula.

## Individual modes, not only the product

The eigenvalues of $iC^{-1/2}SC^{-1/2}$ are unchanged by simultaneous congruence (generalized eigenvalues). If $k\to\infty$, $k=o(n)$, multiply them by $\sqrt{n/k}$. Their empirical law tends to the semicircle of radius 2, and the two extremes tend to $\pm2$.

Indeed $C_*/n=I+o(1)$ in operator norm, and $iS_*/\sqrt{nk}$ is, up to diagonal unitary phases and $o(1)$ operator error, the symmetric path matrix with adjacent weights $\sqrt{j/k}$. The norm is at most two. Odd traces vanish. A normalized trace of order $2h$ is a sum over returning nearest-neighbor walks. Outside $O(h)$ boundary sites the local weight is $(j/k)^h+o(1)$ uniformly at fixed $h$, giving $\binom{2h}h/(h+1)$ in the limit. These are exactly the semicircle moments, whose full support also forces the extreme limits.

For $k/n\to\tau\in(0,\infty)$ the **unscaled** limiting empirical law is that of
$$\frac{2\sqrt{x(1+x)}\sin v}{1+2x+2\sqrt{x(1+x)}\cos v},\qquad
x\sim{\rm Unif}[0,\tau],\quad v\sim{\rm Unif}[0,2\pi]$$
independently. To see this, replace $C_*/n,S_*/n$ by $G/n,K/n$ with vanishing norm error. Approximate reciprocal square root uniformly on the common compact positive spectral interval by polynomials. For any fixed word in the two band matrices the normalized trace is again a sum over bounded-length closed walks. Freezing coefficients at $j/n$ changes each term by $o(1)$ uniformly, and extracting the constant Fourier coefficient enforces return. The two symbols are the denominator and numerator above (reversing the circle coordinate only reverses the sign). Pass to polynomial approximations and then moments on bounded support.

**Checks and limits.** For $F=1$, $n=3,7,20$, $\delta=-1/2,0,2/3$, $z=0,-1/3,1,3/2$ and $k=1,\ldots,8$, direct rational determinants after cancelling $\Gamma(n+\delta)$ agree with the recurrence in all 288 cases. At $z=1$ the pencil is triangular in the polynomial basis, yielding the larger product exactly. For general $F$ the sign of $\beta$ is not assumed. No statement is made here for $k/n\to\infty$ or arbitrary gapped index sets: deleting degrees destroys the particular triangular and recurrence comparison.
