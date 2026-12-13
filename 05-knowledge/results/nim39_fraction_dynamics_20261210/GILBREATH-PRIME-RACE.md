# A prime-square obstruction to a late orange cell

**PROVED for the actual primes.** Number the odd primes $q_0=3,q_1=5,\ldots$. Write $g_i=(q_{i+1}-q_i)/2$, $A(t,i)=(D^t g)_i$, $Dg_i=|g_i-g_{i+1}|$. A photographed orange cell has $A\ge2$. Write $b(t,i)=A(t,i)\bmod 2$. All powers below have fixed positive slack. No hypothesis about the zeros of an $L$-function is needed.

Fix $0<\epsilon<1/2$ and $0<\delta<1$. For every sufficiently large integer $n$, simultaneously for $0\le x\le n^{1-\delta}$ and $0\le r\le n^{1/2-\epsilon}$, the following hold.

1. The length-$n$ gap window starting at $x$ has at least one **odd** entry in its row $r$. This includes $r=0$.
2. If its apex $A(n-1,x)$ is orange, then row $r$ of that window has an entry **at least 3**. In raw units there is a value at least six. In particular, to prove eventual protection of this whole growing region, it would suffice to bring each such cone down to a maximum of two at *one* cut up to that depth. The odd entry then stops the two. The maximum-two premise remains open.
3. For any dyadic $P\le n^{1-\delta}$, the temporal word $b(r,x),\ldots,b(n-1,x)$ fails to have period $P$. In particular both parities occur. At every fixed column, either bit appears at least $(1-o(1))\log_2\log n$ times in the first $n$ readings. These statements concern the actual parity even when the integer boundary conjecture is withheld.

The separation of scales matters. The analytic proof uses a block of primes between two fixed *powers* of a parameter. It applies far inside the proposed [outer staircase](GILBREATH-NESTED-STAIRCASES.md). The assertion for columns comparable to $n$ needs a shorter-interval argument.

## A uniform estimate against every constant slope

Let $\chi$ be the nonprincipal character modulo four, $\chi_0$ the principal character modulo four. For any $0<a<1$ and $0<\eta<1/2$, for every sufficiently large real $X$ and every $c\in[-1,1]$,
$$
 \max_{X^a\le y\le X}
 \left|\sum_{X^a<p\le y} (\chi(p)-c)\right|> X^{1/2-\eta}. \tag{1}
$$
This measures departure from a line in **prime index**. A discrepancy estimate from zero alone would leave the possible mean of a short period untested.

Here is a proof. If (1) fails along a sequence $X\to\infty$, then $c=o(1)$ along it, by the prime number theorem in the two fixed reduced progressions modulo four, evaluated at $X$ and $X^a$. For $\psi=\chi,\chi_0$ set
$$
 F_\psi(s)=\sum_{p>2}\psi(p)\log p\;p^{-s}.
$$
In $\Re s>1/3$ these series have meromorphic continuations
$$
 F_\psi(s)=-\frac{L'}L(s,\psi)+\frac{L'}L(2s,\chi_0)+E_\psi(s),
$$
where $E_\psi$ is holomorphic there. Indeed the second term subtracts the prime squares and all even powers, leaving only absolutely convergent corrections from odd powers at least three. Here $L'/L(2s,\chi_0)$ means the logarithmic derivative evaluated at $2s$. At $s=1/2$ both functions $F_\psi$ have simple pole of residue $-1/2$. The two first logarithmic derivatives are regular there by the alternating series for the Dirichlet beta and eta functions and $L(s,\chi_0)=(1-2^{-s})\zeta(s)$. [Euler product and continuation for Dirichlet functions](https://dlmf.nist.gov/25.15) · [Riemann zeta function](https://dlmf.nist.gov/25.2)

Pick $\max(a,1-2\eta)<b<1$. Choose a sufficiently large **fixed** real $\sigma>1$ and put $K=b\sigma$, $k=\lfloor K\log X\rfloor$. In the closed disk of center $\sigma$ and radius $\sigma-5/12$ there are finitely many other poles of either function. Choose one polynomial $Q$ cancelling them, normalized to $Q(1/2)=1$. This polynomial is fixed before taking $X$ large. No zero-free strip or bound on its degree is required. In the Taylor expansion at $s=\sigma-z$, Cauchy's estimate after subtracting the pole gives
$$
 [z^k]Q(\sigma-z)(F_\chi-cF_{\chi_0})(\sigma-z)
  =-\frac{1-c}{2}(\sigma-\tfrac12)^{-k-1}
     +O_\sigma((\sigma-5/12)^{-k}). \tag{2}
$$
The coefficient has magnitude comparable to $(\sigma-1/2)^{-k}$ along the assumed sequence.

On the convergent-series side multiply (2) by $k!$. For each fixed term of $Q(\sigma-z)=\sum_j Q_jz^j$ the sum to estimate is
$$
 Q_j(k)_j\sum_{p>2}(\chi(p)-c)p^{-\sigma}(\log p)^{k-j+1}
$$
with falling factorial $(k)_j$. Remove the common factor $(\log X)^k$. By Stirling, the magnitude required by (2) is $X^{E+o(1)}$, where
$$
 E=K\log\!\frac{K}{\sigma-1/2}-K .
$$
On $X^a<p\le X$, partial summation against the assumed bound in (1) gives an upper bound $X^{E_{\rm in}+o(1)}$ with
$$
 E_{\rm in}=\tfrac12-\eta+K\log b-\sigma b.
$$
Indeed each weight is unimodal with total variation at most twice its maximum, attained at log scale $u=\log p/\log X=b+o(1)$. Moreover $E-E_{\rm in}=K\log(\sigma/(\sigma-1/2))-(1/2-\eta)>0$ since $b>1-2\eta$.

For both tails, bound by all integers with multiplier two. Their exponent is at most
$$
 E_{\rm out}=\max_{u\in\{a,1\}}\{K\log u-(\sigma-1)u\}.
$$
For clarity, the sum-integral comparison for the unimodal weight costs at most a constant times its maximum on the tail plus its integral there. Substitution $p=X^u$ gives the exponent $K\log u-(\sigma-1)u$, whose maximum is at $K/(\sigma-1)\in(a,1)$ for large fixed $\sigma$. On either exterior interval the endpoint tangent bounds the exponent by a strictly decreasing affine function of distance from that endpoint. Equivalently use $(k-j+1)/\log X$ in place of $K$ before integration, which handles $u$ down to zero. Fixed polynomial and logarithmic factors contribute $X^{o(1)}$. Since $\log u-u/b$ has a strict maximum at $b$, both endpoint exponents are smaller than $E$ once $\sigma$ is sufficiently large. This contradicts (2), proving (1). The finite pole cancellation is what lets the two exponents $a$ and $1/2-\eta$ approach their limiting values independently.

## From discrepancy to the staircase

A periodic sign word with period $P$ has partial sums within $2P$ of its mean times the length, starting at any point and staying in that word. Set $X=n$, choose $a>1-\delta$ and $0<\eta<\epsilon$. All odd primes in $(X^a,X]$ occur in the window of $n$ gaps starting at $x$, by the prime number theorem. This remains true for a start bounded by any fixed multiple of $n^{1-\delta}$, and a length reduced by $O(n^{1-\delta})$. By (1) their signs cannot have period at most $4n^{1/2-\epsilon}$.

Modulo two, $D$ is $\Delta=1+S$ for forward shift $S$. If row $r$ is entirely even, then $\Delta^P g=0$ in the available cone for the smallest power of two $P\ge\max(1,r)$. Since $\Delta^P=1+S^P$, the input gap bits have period $P$. Those bits are the successive XORs of $(q_i-1)/2\bmod2$. A sum over $P$ consecutive bits is constant, so the prime signs have period $2P$ (a shift by $P$ either preserves or negates all signs). This contradicts (1), proving assertion 1.

For assertion 2, if all remaining entries at that cut were bounded by two, a hot apex could only equal two. The maximum-rigidity lemma forces every entry of that cut into $\{0,2\}$. One direct proof follows the two parents of a two, which have values zero and two. By induction the parent cone attaining two already has even top entries. The one extra endpoint must be even too by the parity of the zero parent, since the extreme coefficient in the parity formula is one. This contradicts assertion 1. [Earlier strip theorem](GILBREATH-BOUNDARY-FRONT.md)

For assertion 3 the space and time difference operators exchange roles on this binary array. Explicitly $\Delta_t b(t,x)=b(t,x+1)$. A dyadic temporal period $P$ from time $r$ gives $b(t,x+P)=0$ for $r\le t<n-P$. The successive left entries of the row-$r$ subcone at $x+P$ determine that row by an invertible triangular Pascal matrix. Thus the row is zero on that subcone, contradicting assertion 1 with the shortened window and translated start. In particular setting $P=1$ shows that each symbol occurs in the band $[\lfloor n^\alpha\rfloor,n)$ for every fixed $0<\alpha<1/2$ and all sufficiently large $n$. Iterating $n\mapsto\lfloor n^\alpha\rfloor$ supplies disjoint bands, numbering $\log\log n/|\log\alpha|+O_\alpha(1)$ before reaching a fixed cutoff. Let $\alpha$ increase to $1/2$ to obtain the claimed limiting lower bound.

There is a direct Collatz interpretation. Read this vertical word as the even/odd itinerary for $T(y)=y/2$ or $(3y+1)/2$ on the two-adic integers. Each finite prefix selects a unique residue modulo the matching power of two by successive parity lifting. For each fixed $x$ the encoded seed can never enter a cycle of dyadic length, by assertion 3. This is a statement about two-adic codes. Positive integer convergence is not assumed. The parity trace loses even excess heights, so the arithmetic statements above supply an obstruction and a reduction, leaving the maximum-two estimate as an independent problem.


## The comparison boundary itself needs growing linear memory

**PROVED.** More generally choose **any** scan of the cells on the successive right diagonals $k=0,1,\ldots$, recording
$$
 w_k=b(k-i_k,i_k),\qquad 0\le i_k\le k,\qquad i_{k+m}=i_k+h
$$
for fixed $0\le h\le m$, $m\ge1$. The shift rule may start at a fixed index $k_0$. Suppose a binary homogeneous linear recurrence of order $d$, with constant coefficients, holds wherever defined on the first $n$ readings. Then
$$
 d\ \ge\ (1/(2m)-o(1))\log_2 n.
$$
This includes the vertical wall neighbor and the top tape ($m=1$), the two alternating exterior reads of $t<i$ ($i_k=\lfloor k/2\rfloor$, $m=2$), and the four exterior reads for $i\ge3t$, $i\ge1$ ($i_k=\lceil3k/4\rceil-1$ for $k\ge1$, $i_0=0$, $m=4$). See the [endpoint tournament and its exterior readings](GILBREATH-STAIRCASE-TOURNAMENT.md). A fixed-dimensional binary linear machine therefore cannot emit any of these infinite prime words. Their two-adic Collatz encodings cannot enter *any* finite cycle, since eventual periodicity gives a fixed recurrence after a fixed shift. This does not decide convergence of any positive integer.

Indeed, on a top bit sequence let $L_k(S)=S^{i_k}(1+S)^{k-i_k}$. Reading the constant position of $L_k(S)g$ gives $w_k$. The $L_k$ are monic of degree $k$, and $L_{k+m}=L_k B$ for $B=S^h(1+S)^{m-h}$ once $k\ge k_0$. If $C(E)$ is the monic degree-$d$ time recurrence and $E$ is forward shift, there is a recurrence $H(E^m)$ of degree at most $md$ annihilating the same segment. To see this, use the characteristic polynomial $H$ of the $m$th power of the order-$d$ companion matrix. Extend the finite word by its recurrence, which does not change any of the given bits. The zero word can use $H=1$. Consequently
$$
 (L_k(S) H(B(S))g)_0=0,\qquad k_0\le k<n-md.
$$
These equations reduce to an ordinary spatial recurrence. If $k_0=0$, triangularity forces the first $n-md$ positions of $H(B)g$ to vanish. For a fixed initial exception, one can keep the same argument after multiplying by a fixed polynomial. For each residue class take the first index $j\in[k_0,k_0+m)$ and use the $m$ polynomials $L_j$. Their degrees are consecutive. On the module over $\mathbb F_2[B]$, the monomials $1,S,\ldots,S^{m-1}$ form a basis, by monic division. The $m$ rows $L_j$ have nonzero determinant in that basis because any nonzero combination with polynomial coefficients in $B$ has a unique largest degree, as the degrees of its nonzero terms are distinct modulo $m$. The adjugate expresses each $S^u$ for $0\le u<m$, times the same fixed nonzero determinant $J(B)$, as a combination of the $L_j$. Multiplying by powers of $B$ and applying the displayed equations shows that $J(B)H(B)g$ vanishes for the first $n-md-O(1)$ positions, again by triangularity of $S^uB^v$. All losses here depend only on the fixed scan.

The resulting monic spatial recurrence has degree at most $md+O(1)$. A binary word obeying such a recurrence is eventually periodic with preperiod and period at most $2^{md+O(1)}$, by counting states of its extension. If $md\le(1/2-\epsilon)\log_2 n$ for infinitely many $n$, the resulting prime sign word after the preperiod would have period at most twice that bound. This contradicts (1) applied on $(n^{3/4},n]$ with $\eta<\epsilon$. This proves the bound.
