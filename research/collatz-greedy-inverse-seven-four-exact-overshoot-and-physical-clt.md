# Where the greedy inverse 7/4 clock lands: exact overshoot, Gaussian time and physical ancestor size

Let $z$ be an odd positive unit modulo three. At each step replace $z$ by $(2^e z-1)/3$, with the **least** $e\ge1$ making this again a positive odd unit. For odd units this gives a literal odd ancestor. On the 3-adic units use the same least-exponent rule (integrality and unit condition only). Set
$$E_n=\sum_{i\le n} e_i,\quad C_n=7n-4E_n,\quad \tau=\inf\{n:C_n\ge B\},\quad B=1,2,\dots.$$
We solve this stopped law rather than replacing the original credit by a random walk with an unspecified bounded error. The distinction changes the three boundary equations.

## Shrinking the process to one integer

Start under Haar conditioned on either nonzero residue modulo three. Write $h=1$ on state 1 and 0 on state 2. In order of residues $1,2,4,5,7,8$ modulo nine the least exponents are $2,1,2,3,4,1$, the next states are $1,1,2,1,1,2$. Conditional on the revealed residue, the remaining digits refresh since changing $z$ by $9w$ changes the child by $3\cdot 2^e w$. Thus
$$L_i=e_i-h_{i-1}+h_i$$
is independent uniform on $1,2,4$ at every step, and $h_i=0$ exactly on $L_i=1$. These are the greedy residue and coboundary observations; the exponents themselves are not independent.

Put $S_n=\sum(7-4L_i)$ and $d=B+4h_0$. The true credit is $S_n-4h_0+4h_n$. Just before a possible hit let $m=d-S_n>0$. The increments of $S$ are $3,-1,-9$, but for the next credit comparison they contribute **$3,3,-5$** after restoring the last state. Thus at $1\le m\le3$ the first two symbols both hit with overshoot $3-m$, while the third sends the distance to $m+9$. In particular the landing state is a fair bit independent of the first-hit time and overshoot, conditional on hitting, even with any finite horizon. This exact symmetry is under Haar.

## Three decaying roots

For overshoot $j=0,1,2$ let $F_j(m;t)$ count eventual first hits with that overshoot, weighted by $t^\tau$ starting at distance $m$. Then
$$
3F_j(m;t)=t\begin{cases}
2[3-m=j]+F_j(m+9;t),&1\le m\le3,\\
F_j(m-3;t)+F_j(m+1;t)+F_j(m+9;t),&m\ge4.
\end{cases}
$$
For $t$ near one take the three small roots $x_i(t)$ of
$$t(1+x^4+x^{12})=3x^3.$$
The answer is
$$F_j(d;t)=\sum_i A_{ij}(t)x_i(t)^d,\qquad
\sum_i x_i^m(3-tx_i^9)A_{ij}=2t[3-m=j]\quad(m=1,2,3).$$

Indeed $\Lambda(u)=(u^3+u^{-1}+u^{-9})/3$ is strictly convex on log scale and has negative log-coordinate derivative at 1. Let $u_*>1$ be the other solution of $\Lambda=1$, and $r=1/u_*$. On any fixed circle $r<R<1$ Rouché gives three interior roots for $t$ near one since $\Lambda(1/R)<1$. They are simple at 1: the monic polynomial is squarefree even modulo two (derivative $x^2$, constant 1). The matrix is a Vandermonde times nonzero column factors. This expression satisfies the recurrence and is bounded in $m$. For real $t<1$ near one bounded solutions are unique by sup-norm contraction. Analyticity of the actual expectation near one follows from
$\Pr(\tau=n)\le R^{d-4}\Lambda(1/R)^n$ by the exponential moment of $S_n$. Hence the formula extends across one.

At $t=1$ the unique largest of the three moduli is $r$: no modulus strictly between $r$ and 1 is possible, and equality in the triangle inequality at $r$ forces both the third and fourth powers to be positive real. The other roots $y,\bar y$ form a conjugate pair (negative real roots are impossible). If
$$
(a_0,a_1,a_2)=
\frac{2(1,-y-\bar y,y\bar y)}{r(3-r^9)(r-y)(r-\bar y)},
$$
then
$$\Pr(\tau<\infty,C_\tau-B=j)=a_j r^d+O(|y|^d).$$
This is the first row of the inverse system, by eliminating the other columns with the polynomial $(X-y)(X-\bar y)$. Each $a_j>0$: nonnegativity follows from the formula, and $a_1=0$ would force a purely imaginary root, impossible by the displayed polynomial. Numerically $r\simeq0.7790031$, $|y|\simeq0.6656558$ and the coefficients are about $(0.548175,0.399843,0.242895)$. These are **not** normalized conditional probabilities.

## Time and actual physical gain

Define $\mu,\sigma^2$ as the mean and variance of $a=3,-1,-9$ with probabilities $u_*^a/3$. Conditional on a hit and **any one** overshoot as $B\to\infty$,
$$
\frac{\tau-d/\mu}{\sqrt{d\,\sigma^2/\mu^3}}\Longrightarrow N(0,1).
$$
In fact the dominant root $x(t)$ continuing $r$ satisfies $e^s\Lambda(1/x(e^s))=1$. Twice differentiating, $\log(x(e^s)/r)=s/\mu+s^2\sigma^2/(2\mu^3)+O(s^3)$. Substitute $s$ of order $i/\sqrt d$ into the exact formula, divide by the value at zero and center. The analytic prefactor ratio tends to 1 and the other two roots are exponentially suppressed. This proves the characteristic-function limit. It is not a local limit without a lattice restriction: $\tau\equiv-(B+j)\pmod4$.

Now sample odd integers in $[X,2X]$ of the given initial state. Fix $0<\delta<1$, scan through $n_X=\lfloor(1-\delta)\log_3 X\rfloor$ and let $B\to\infty$ with
$$B\le\alpha\log X,\qquad \alpha<(1-\delta)\mu/\log 3.$$
The time limit puts $1-o(1)$ of each overshoot's hitting mass within this scan. Every depth-$n_X$ event is a union of residue classes modulo $3^{n_X+1}$, each with relative counting error $O(3^{n_X+1}/X)$ on the odd shell. This applies to **any** subevent including rare hits. Thus the same leading constants and conditional CLT hold for hits within the physical scan.

Write $R_i=3^i/2^{E_i}$ and $D_n=\frac13\sum_{i=1}^n R_i$. The actual ancestor $z_n=(z-D_n)/R_n$ by induction. For every first hit within the scan, **deterministically**
$$
 D_\tau \le n_X 2^{(B+2)/4}/3=o(X),
$$
because $R_i=2^{C_i/4}(3/2^{7/4})^i$, and $\mu/\log 3\simeq1.40063<4/\log 2$. Hence
$$\log_2(z/z_\tau)=(B+j)/4+(\log_2 3-7/4)\tau+o(1)$$
uniformly there. In particular conditional on any overshoot and a hit in the scan, the actual log gain divided by $B$ tends in probability to $1/4+(\log_2 3-7/4)/\mu\simeq0.1427454$, with Gaussian fluctuations on the square-root scale given by that same affine formula.

This is a rare-event result on greedy **inverse** paths. It does not show descent of any fixed forward start. Compare the [endpoint products and entrance factors](https://github.com/plasma-ai/collatz/blob/356812b5f350b4c518d42897b2b8d17495ff7754/paper/parts/p04_backward_tree/profile_endpoints.tex#L715-L747): the boundary cannot be omitted from a stopped law, but that source works on injective forward sets, not this probability space.
