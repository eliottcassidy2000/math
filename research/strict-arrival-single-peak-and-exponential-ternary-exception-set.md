# A single shifted-count test and an exponential ternary exception bound for strict arrivals

This is a deduction from the [prescribed-class convolution](https://github.com/plasma-ai/collatz/blob/356812b5f350b4c518d42897b2b8d17495ff7754/paper/parts/p04_backward_tree/strict_arrivals.tex#L59-L132) and [the boundary proof](https://github.com/plasma-ai/collatz/blob/356812b5f350b4c518d42897b2b8d17495ff7754/paper/parts/p04_backward_tree/strict_arrivals.tex#L331-L417), not an independent proof of their inputs. Their terminal question concerns **fixed** targets. Below a single moving count detects the whole shifted law even there. The estimate proving typicality is not pointwise at a specified positive integer.

Use the shortcut map $T(x)=x/2$ or $(3x+1)/2$ according to parity. For a positive unit target $y$ modulo 3, a strict arrival at time $L$ satisfies $T^{L-b}x>2^{b/16}y$ for $1\le b\le L$. Write $D_L^I(k;y)$ for its count at $k$ odd departures, multiplied by $3^k2^{-L}$, with offset $y-3^k2^{-L}x$ in $I=(0,z)$, $2^{-A_0\sqrt L}\le z\le1/4$. Fix $A_0\ge1$. Use the source's $B=B_y(I)\gg z$, $g=\lfloor\log_2(1/z)\rfloor$, $m=\lceil24(L^{1/4}+\log_2(1/z))\rceil$ and $p_L(k)=2^{-L}\binom Lk$.

## Peak deficit

Let $\mu(h)=D_m^I(h;y)/\sum_j D_m^I(j;y)$, $X=(2h-m+g)/\sqrt L$ under that law, and $a=(2k-L+g)/\sqrt L$. For every fixed central range $|2k-L|\le A\sqrt L$,
$$R_k:=e^{-(2k-L)^2/(2L)}\frac{D_L^I(k;y)}{B p_L(k)}
=\mathbb E_\mu e^{-(X-a)^2/2}+o(1).$$
Indeed the source short mass is $B+o(z)$, and its convolution error is $o(z/\sqrt L)$. Uniform central Stirling gives the displayed exponent after completing the square in the ratio $p_{L-m}(k-h)/p_L(k)$, since $m=O(\sqrt L)$. All errors here are uniform, including in the target. The same right side applies if $D_L^I$ is replaced by $Q2^{-N_L}\mathcal N(I)$ in either of the source's prescribed-class ranges with these same residual parameters. This uses the strict-height restoration in that theorem, not an assumption of independent prefixes.

Take $k_*$ nearest $(L-g)/2$. Its $a$ is at most $1/\sqrt L$ in absolute value. Since $1-e^{-x^2/2}\asymp\min(x^2,1)$ and the Gaussian kernel has derivative bounded by one,
$$
1-R_{k_*}=\mathbb E_\mu[1-e^{-X^2/2}]+o(1),\qquad
\sup_{|2k-L|\le A\sqrt L}|R_k-e^{-a^2/2}|
\le C\sqrt{(1-R_{k_*})_+}+o(1).
$$
Use Cauchy–Schwarz on $\min(|X|,1)$. Thus saturation at this one odd count, concentration $X\to0$ in the short law, and the full shifted formula
$$
D_L^I(k;y)/(Bp_L(k))=\exp(-(2(2k-L)g+g^2)/(2L))+o(1)
$$
for all fixed central ranges are equivalent along *any* target sequence. At the peak the deficit cannot be hidden by cancellation between opposite fluctuations.

## Exceptional targets, uniformly over the continuum of widths

For each fixed $\epsilon>0$ there is a bank of residue classes modulo $3^{M_L}$, $M_L=\lceil24(L^{1/4}+A_0\sqrt L)\rceil$, occupying fraction at most $O(\exp(-c_\epsilon\sqrt L))$ of the units, such that **outside the bank**, every positive representative satisfies
$$\sup_{z,k}|R_k-e^{-a^2/2}|\le\epsilon$$
for all sufficiently large $L$ in the indicated ranges. No density or independence of the physical paths is assumed.

For fixed $(m,g)$ a positive offset below $z\le2^{-g}$ forces the last $g$ bits zero. Discard strictness and the remaining offset test. Keep only words with $h\ge1$ and $|2h-m+g|>\eta\sqrt L$. For each, put weight $3^h2^{-m}$ on the single unit target class modulo $3^h$ specified by its integral inverse. Call the resulting total $Z(y)$. This single coarse bound dominates the bad short mass for **all** $z$ producing that pair. The uniform-unit mean over the larger modulus is at most
$$
\frac32\,2^{-g}\Pr\{|2\,{\rm Bin}(m-g,1/2)-(m-g)|>\eta\sqrt L\}
\le 3\,2^{-g} e^{-\eta^2 L/(2(m-g))}.
$$
Indeed the cylinder frequency $(3/2)3^{-h}$ cancels the $3^h$, and the last estimate follows from the sign moment bound $\cosh t\le e^{t^2/2}$. For fixed $0<\eta<1$, discard those targets with $Z(y)>\eta c_0 2^{-g}$, where the short mass is uniformly at least $c_0 2^{-g}$ by $B\gg z>2^{-g-1}$ and the short-mass estimate. Markov and the union bound over at most $(M_L+1)^2$ pairs give the exponential fraction. Else $E\min(|X|,1)\le2\eta$ for all widths. Choose $\eta<\epsilon/3$ and absorb the uniform errors. The positive-integer strictness test need not be determined by the residue; only the exceptional **majorant** is.

Consequences:

* For each fixed tolerance, the limsup of the bad cylinders in the 3-adic units has Hausdorff dimension strictly below one: the sum of the $s$-powers of their diameters is bounded by a constant times $\sum_L 3^{(1-s)M_L}e^{-c_\epsilon\sqrt L}$, finite for $s<1$ sufficiently close to one. No common strict dimension drop for the union over all tolerances is claimed.
* For any random target sequence whose maximum unit residue probability modulo $3^{M_L}$ is $3^{-M_L}\exp(o(\sqrt L))$ or smaller, the shifted formula holds almost surely uniformly in $z,k$, by summability and countably many tolerances. No independence between lengths is needed. For example, in a uniform complete ternary block one can prescribe any $o(\sqrt L)$ ternary digits, with the units digit compatible.
* A fixed positive integer is not supplied by that statistical conclusion. The single-count test is a reduction there, not a convergence theorem for its offset distribution. No individual Collatz descent follows.
