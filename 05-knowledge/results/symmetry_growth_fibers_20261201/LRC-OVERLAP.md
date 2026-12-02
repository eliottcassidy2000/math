# Sharp circle overlaps for the septimal clock

**PROVED.** At threshold $1/14$, a distinct-parent speed pair on the one-dimensional circle model of the [clock reduction](LRC-DEPTH.md) has limiting overlap in $[1/91,1/14]$. The minimum occurs only for an unshifted pair with absolute primitive slope ratio $13$ or $1/13$. All other pairs in this model have overlap at least $1/84$. The calculation below concerns continuous fractions on the specified circles. Controlling their discrete errors is a further step.

## A bound for every odd prime

Let $I_p=\{\|x\|<1/(2p)\}$ and take coprime positive $a\le b$, both prime to $p$. Write $K^{(p)}(a,b)$ for the unshifted fraction. Under $bt=y\bmod1$ the $b$ preimages produce $b$ equally spaced values of $at$ because $a$ is a unit modulo $b$. Between $\lfloor b/p\rfloor$ and $\lceil b/p\rceil$ of those lie in $I_p$, independently of the starting point. If $b\ge p$, integrating over $y\in I_p$ gives
$$
 K^{(p)}(a,b)\ge\frac{\lfloor b/p\rfloor}{pb}\ge\frac1{p(2p-1)} .
$$
Indeed $b\le(p+ p-1)\lfloor b/p\rfloor$. If $b<p$ the central interval has length $1/(pb)$ and proves the same bound. For distinct slopes $b\ge2$, the upper bound from the same conditioning is $\lceil b/p\rceil/(pb)\le1/(2p)$, since $2\lceil b/p\rceil\le b$ for integers $p\ge3$, $b\ge2$. Both extremes are attained: the pairs $(1,2p-1)$ and $(1,2)$ have precisely their central overlap up to endpoints.

For an offset of exact denominator $p^e$, averaging over its unit multiples gives $K^{(p)}$ at $e=0$, $(1/p-K^{(p)})/(p-1)$ at $e=1$, and $1/p^2$ at $e\ge2$. In the Fourier calculation below, replace seven by $p$ and $-1/6$ by $-1/(p-1)$ to obtain these identities. For different parents the equal-slope cases at $e=0,1$ are excluded. Consequently every different-parent circle model, including the uniform two-torus, has overlap between $1/[p(2p-1)]$ and $1/(2p)$.

## The unshifted circle

Let $I=\{x\in\mathbb R/\mathbb Z:\|x\|<1/14\}$. For coprime positive integers $a,b$, both prime to 7, write
$$
 K(a,b)=\int_{\mathbb R/\mathbb Z}1_I(az)\,1_I(bz)\,dz .
$$
The Haar measure is normalized to one. If $(a,b)\ne(1,1)$, then
$$
  \frac1{91}\le K(a,b)\le\frac1{14}.
$$
The lower endpoint occurs exactly at $\{a,b\}=\{1,13\}$. All other distinct slopes give $K(a,b)\ge1/84$. The upper endpoint occurs exactly at $\{1,2\}$.

Here is the inherited Bernoulli overlap formula. The nonconstant Fourier coefficients of $1_I$ are $\sin(\pi n/7)/(\pi n)$. Orthogonality leaves only the common harmonics of $a$ and $b$. Product-to-sum and the Fourier series of $B_2(x)=x^2-x+1/6$ give
$$
 K(a,b)=\frac1{49}
 +\frac{B_2(\{(a-b)/14\})-B_2(\{(a+b)/14\})}{ab},
 \qquad |K(a,b)-1/49|\le\frac1{4ab}.
$$
This identity is established in [THM-739, pairwise coprime bad overlap](../../../01-canon/theorems/THM-739-pairwise-coprime-bad-overlap-exact-bernoulli-closed-form.md) and used with oriented denominators in [THM-4450, absorbed-label overlap hierarchy](../../../01-canon/theorems/THM-4450-lrc14-absorbed-label-overlap-hierarchy-and-component-address-decoder.md).

Take $a\le b$. At $ab\ge30$ the bound $1/49-1/120>1/84$ suffices for the lower endpoint. For $ab\le29$ and $b\le12$, the central interval alone contributes $1/(7b)\ge1/84$. At $b=13$ only $a=1,2$ remain. For $a=1$ the central interval is the entire overlap, up to endpoints, since the nearest other tooth begins at $(1-1/14)/13=1/14$. For $a=2$, besides the central interval, the open interval $(13/28,85/182)$ and its reflection contribute length $1/364$ each, giving at least $3/182>1/84$. If $ab\le29$ and $b\ge14$, the unit condition and the product bound force $a=1$, $15\le b\le29$. The teeth centered at $0,\pm1/b$ all fit inside the first bad arc up to endpoints, giving $K\ge3/(7b)>1/84$.

For the upper bound, $ab\ge5$ gives $K\le1/49+1/20<1/14$. The remaining distinct pairs have $a=1$ and $b=2,3,4$, with only the central tooth contributing $1/(7b)$. This proves the equality statements.

## Averaging a mark with prime-power denominator

Use coprime nonzero integers $a,b$ prime to 7. For a phase $d$ let $K_d$ be the normalized Haar fraction of the circle $aY-bX=d$ that lies in $I^2$. Signs may be absorbed by coordinate reflections in $K_0=K(|a|,|b|)$. Resolving the circle using Fourier coefficients of the two interval indicators gives an absolutely convergent series
$$
 K_d=\frac1{49}+
 \sum_{n\ne0}\widehat{1_I}(an)\widehat{1_I}(bn)e^{2\pi i n d}.
$$
For $d=0$ this is the formula above. Every term with $7\mid n$, $n\ne0$, vanishes.

If $e\ge1$ and $s$ is a unit modulo $7^e$, average $K_d$ over $d=su/7^e$ for all unit residues $u$. The mean of the exponential at $n$ is zero unless $7^{e-1}\mid n$. It is $-1/6$ when $7^{e-1}\mid n$ and $7^e\nmid n$, and it is one when $7^e\mid n$. This follows directly by subtracting the geometric sum over the multiples of 7 from the sum over all residues. The resulting fraction is exactly
$$
 \begin{cases}
 K_0, & e=0\quad\text{(unshifted)},\\[2pt]
 (1/7-K_0)/6, & e=1,\\[2pt]
 1/49, & e\ge2 .
 \end{cases}
$$
The case $|a|=|b|=1$ at $e=0,1$ encodes signed equality of the two speed classes modulo $7^{k-1}$. These cases are absent for different parents. At $e=1$ and distinct absolute slopes, $K_0\le1/14$ gives a marked fraction at least $1/84$, and the fraction is at most $1/42$. The deeper marks are exactly flat. The claimed bounds follow.

## When the discrete minimizers stabilize

**PROVED, with finite base cases.** For each $k\ge5$, put $N=7^k$ and $U(t)=t-\lfloor t/7\rfloor$. Among different-parent pairs the minimum signed primitive count is $U(\lfloor N/182\rfloor)$, attained only at ratios $\pm13^{\pm1}$. The maximum is $U(\lfloor N/28\rfloor)$, attained only at ratios $\pm2^{\pm1}$. Signs and inverses are taken modulo $N$. The onset at five is sharp for the minimizer: twelve signed ratios tie at depth four. The rounded count at depth five is $79$ in a population of $7{,}203$ signed primitive numerators, giving a finite fraction strictly below $1/91$.

For $k\ge9$, use the shortest relation of sup norm $b$ in the [clock proof](EIGHT-SPEEDS.md). If $b\ge1000$, the fundamental-cell bound with $D=1000$ and $N\ge7^9>(4D)^2$ puts the overlap between $1/49-8/1000$ and $(1/7+28/1000)^2$. The upper bound follows by expanding the square by the same cell diameter used for the lower bound. These are strictly between the finite fractions for 13 and 2, respectively. Indeed the special ratios have exactly the counts in the statement by testing positive primitive $t$ in the central arc. The other tooth for ratio 13 first meets its boundary at $1/14$, unattainable at odd denominator. Dividing each count by $3N/7$ differs from its circle fraction by at most $7/N$ directly from the floor formulas.

If $b<1000$, the [grid error estimate](EIGHT-SPEEDS.md) bounds the absolute error by $6b/N<6000/7^9$. An unshifted nonspecial pair is bounded below by $1/84$ apart from slope 13, and above by $1/21$ apart from slope 2: for larger winding $m\ge3$, $\lceil m/7\rceil/m\le1/3$. Primitive torsion averages lie in $[1/84,1/42]$ for $e=1$ or equal $1/49$ for $e\ge2$. Since $6000/7^9+7/7^9<1/84-1/91$, these errors preserve the strict gap at the minimum and at the maximum. An unshifted special winding means exactly the special modular ratio, up to inverse and sign. The [finite ratio census](overlap_replay.cpp) gives the claimed extrema and all ties for $5\le k\le8$ and the depth-four tie.
