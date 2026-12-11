# A uniform square-root tail at the scale of the initial edit

**PROVED.** Let $X$ be Haar on $\mathbb Z_2$, $Q$ the ordinary accelerated Collatz code and $d>0$ an ordinary finite XOR mask with binary length $k$. Write $S=Q(X)\oplus Q(X\oplus d)$ and $\ell(s)=\lfloor\log_2 s\rfloor+1$ for a positive integer. There is an absolute constant $C$ such that for all $d$ and $h\ge1$,
$$
             \Pr(\ell(S)>h)\le\min(1,C\sqrt{k/h}).
$$
Consequently for every $0<p<1/2$ there is $C_p<\infty$ with
$$
                 k^p\le \mathbb E\,\ell(S)^p\le C_p k^p .
$$
For $p\ge1/2$ this moment diverges for every fixed $d$. The earlier absolute lower-tail bound for a random $k$-bit mask has the same scale. The individual and collective lower statements have different quantifiers. [Fixed-mask half-moment and averaged lower bound](EDIT-TAIL.md) · [Strict length increase](EDIT-MASS.md)

## A uniform affine estimate after a burn-in

Use the affine chain start $(j,e)$ with normalized real size $|f|=|e|3^{-\max(0,j)}$ and absolute level $a=|j|$. Fix $0<\theta<1$, for example $\theta=1/2$. Uniformly over all admissible starts,
$$
       \Pr_{j,e}(\tau>t)\le\min(1,C_\theta(1+a+|f|^\theta)/\sqrt t).
$$
At level zero the cumulative expected return cost $1+|e|^\theta$ and the expected number of excursions are $O_\theta(1+|e|^\theta)$ as proved in the companion. At level $a>0$ the initial passage, truncated at $0$ or $L$, costs $O(aL)$ in expectation with chance at most $a/L$ of hitting $L$ first when $a<L$. If $a\ge L$ use probability one. The offset $e_*$ at its actual arrival to zero satisfies
$$
       \mathbb E|e_*|^\theta\le s^a |f|^\theta+C_\theta
$$
with $0<s<1$ from THM-4581(2): in its compensated Lyapunov estimate, $G(a,i)=2\min(a,i)\le2i$ and the error per visit is $O_\theta((1+v_2(i))s^{i-1})$. The resulting sum is bounded independently of $a$. Apply the zero-level estimate to $e_*$, divide the time budget between the initial passage and the remaining time, and take $L\asymp\sqrt t$. This proves the displayed uniform bound and also $\mathbb E_{j,e}J\le C_\theta(1+|f|^\theta)$ independently of $a$. [Occupation and return-cost proof](AFFINE-MERGE-TIME.md) · [THM-4581, local and return drifts](../../../01-canon/theorems/THM-4581-haar-coalescence-affinely-related-collatz-orbits-merge-almost-surely.md)

There is a different contraction in the physical clock. By THM-4581(1a), $|f'|\le A(c)|f|+1/2$ with $A(0)=1/2,A(1)=3/2$ and a conditional fair coin $c$, including the departure bound at level zero. Therefore
$$
  \mathbb E|f_n|^\theta\le q^n|f_0|^\theta+C_\theta,\qquad
     q=\tfrac12(2^{-\theta}+(3/2)^\theta)<1 .
$$
Strict concavity gives the last inequality. The signed slope exponent is a martingale with conditional second moment of each increment at most one, so $\mathbb E|j_n|\le |j_0|+\sqrt n$. These estimates permit the chain to run a deterministic number of steps before applying the uniform passage bound.

For the finite edit, condition on the first $k$ raw bits. As in the weight-tail calculation, the future starts from $(j_0,e_0)=(m'-m,b'-3^{m'-m}b)$ with $m,m'$ individually binomial $(k,1/2)$. Hence $\mathbb E|j_0|\le\sqrt k$. Each of $b,b'$ is $O(3^k)$, for instance by iterating $T(u)\le(3u+1)/2$ from $0\le u<2^k$. The normalization implies $|f_0|\le b+b'=O(3^k)$. After $n=\lceil Ak\rceil$ more steps, with an absolute $A$ chosen for the fixed $\theta$, the two bounds above give $\mathbb E|f_n|^\theta=O(1)$ and $\mathbb E|j_n|=O(\sqrt k)$. If $h\ge 2(k+n)$, condition at that time and apply the uniform affine bound to the remaining $h-k-n\ge h/2$ steps. The probability that an output bit still changes at or beyond $h$ is at most the resulting survival probability. For smaller $h$ increase the absolute constant. Integrating the tail gives the subcritical moment bound. The lower moment bound follows from strict length increase, and the critical divergence follows from the existing fixed-mask lower tail.

## The coefficient of the weight tail

**PROVED.** The coefficient $D_d$ of the exact weight-tail formula satisfies $D_d\ll\sqrt k$ uniformly for $\ell(d)=k$, and its mean over all $k$-bit masks is $\asymp\sqrt k$. More generally the expected number of excursions of a fixed affine chain obeys
$$
              \mathbb E_{j,e} J\ll 1+\sqrt{\log(2+|f|)}.
$$
Indeed run $n\asymp1+\log(2+|f|)$ physical steps until the fractional moment of $f_n$ is bounded. The expected number of subsequent zero departures is then uniformly bounded. Before that time at most $n$ jumps have occurred. The signed jump skeleton is simple symmetric until absorption and can be extended by fresh steps. The expected visits of this walk to zero in its first $n$ jumps are at most $C\sum_{i\le n}(i+1)^{-1/2}=O(\sqrt n)$ uniformly over its starting position, by the central binomial bound. This proves the excursion estimate. The section formulas now give $D_d=\mathbb E(|j_0|+\mathbb E_{j_0,e_0}J)\ll\sqrt k$.

For the lower bound averaged over uniform $d\in[2^{k-1},2^k)$, the first $k-1$ raw bits of the two inputs are independent and uniform, and these produce independent binomial $(k-1,1/2)$ counts. Appending their next parities changes the difference by at most one. The absolute mean difference of the first two counts is $\sim\sqrt{k/\pi}$: it has the law of $\operatorname{Bin}(2k-2,1/2)-(k-1)$, whose absolute mean follows by summing its binomial probabilities or by the central limit theorem and uniform integrability. This lower bounds the mean of $D_d$ up to one. [Weight tail and coefficient definition](AFFINE-EXCURSIONS.md)

## Resampling gives a finite upper exponential growth rate

Let $D_0=d$ be fixed and at each step draw a fresh Haar base for the edit. For $0<p<1/2$ and $L_n=\ell(D_n)$ the conditional moment bound gives $\mathbb E L_n^p\le C_p^n L_0^p$. For each $R>C_p^{1/p}$, $\sum_n\Pr(L_n>R^n)<\infty$. Borel–Cantelli shows $\limsup_n L_n^{1/n}\le C_p^{1/p}$ almost surely. The earlier uniform exponential bound on early completions, applied conditionally at each step with $L_n\ge L_0+2n$, also gives $\liminf_n L_n^{1/n}\ge(1-(\log_2 3)/2)^{-1}$. Thus the resampled bit lengths have finite positive lower and upper exponential rates. The fresh-base conditional estimate is used for the upper bound. The corresponding upper bound for repeated coding of the same two addresses remains open. [Early completion and length grading](EDIT-MASS.md)

## A finite-shell mixing-time lower bound in both parameters

For $k\ge1$ start the width-$h$ valuation-$k$ chain at $2^k$. The same argument applies to the two odd classes starting at 1 or 3, with starting bit length at most two. Write $l_0$ for that length and take $H=\lfloor h/2\rfloor\ge k+2$. At step $n$, the event of width-$h$ residue below $2^H$ has mass at least $1-C_p^n(l_0/H)^p$, since it contains the event $L_n\le H$ in the consistent finite-edit lift. Uniform on the shell, or on either odd mod-four class, gives it mass exactly $2^{H-h}$. Hence
$$
 d_{\rm TV}(B_h^n(d,\cdot),\Pi_{h,d})\ \ge\ 1-C_p^n(l_0/H)^p-2^{H-h}.
$$
In particular one-step TV tends to one whenever $h/(k+1)\to\infty$ for these starting states. For any fixed TV threshold below one the worst-state mixing time in the shell is at least $c_p\log(h/(k+1))-O_p(1)$, using any moment constant $C_p>1$. Near the opposite limit, one step mixes every row when $2^{h-k}=o(\sqrt k)$. The relative-width regime between these theorems remains open. [One-step mixing for high sections](SECTION-LIMIT.md) · [Finite shell classes](EDIT-SHELLS.md)
