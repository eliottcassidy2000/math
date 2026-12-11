# Sharp growth and Gaussian fluctuations in a finite-edit class

For a Haar 2-adic address $x$, let $J_h(x)$ count the nonnegative **finite** masks $d$ for which the full difference $Q(x)\oplus Q(x\oplus d)$ fits in $h$ bits. Include the zero edit. Let $g_h$ be the number of odd steps among the first $h$ ordinary accelerated Collatz steps of $x$. Almost surely
$$
       \log_2 J_h(x)=h-g_h\log_2 3+O(\log(h+2)).
$$
The same estimate holds when counting only moves to a larger address, and when counting only moves to a smaller address, including zero in each count. Here the sign of $(x\oplus d)-x$ is well-defined because this difference is an ordinary integer. Thus the entropy rate of these actual moves is $\gamma=1-\tfrac12\log_2 3$. The randomness in the leading fluctuation comes from the observed odd-step count. [Earlier one-sided stretching bound](EDIT-MASS.md) · [Atom and shell classification](WAVELET-LIMIT.md)

**PROVED.** Write $x=a+2^h z$ with $0\le a<2^h$. The $h$-bit parity word $w=Q_h(a)$ has weight $g$, affine endpoint $t=T^h(a)$, and offset $B_w$ defined by $2^h t=3^g a+B_w$. In particular $0\le t<3^g$ by comparing the canonical raw inputs $a$ and $a-2^h$. For almost every $x$, $J_h(x)$ equals the number of words with the same pair $(g,t)$ as $w$. Indeed an arbitrary finite raw edit above this window changes $z$ to $z\oplus e$ for some finite $e$. For equal future parity tails one needs
$$
    3^g z+t=3^{g'}(z\oplus e)+t'.
$$
On each cylinder fixing the changed bits, $z\oplus e-z$ is a fixed integer. Distinct slopes allow only one $z$ there. Equal slopes force $t=t'$ and $e=0$, by the endpoint range. Conversely every other low address in the same class yields the same future for every $z$. Countability gives a common conull set for all $d,h$. This argument compares finite alterations of a typical orbit without assuming that any positive integer reaches 1.

Put $R_g=2^h/3^g$ and call a word class *small* if its size is below $R_g/h^4$. There are at most $3^g$ classes at weight $g$. The probability of lying in a small one is at most $(h+1)/h^4$, by counting words at each weight and dividing by $2^h$.

For the upper bound set $Y_h=B_w/2^h$. It starts at zero and satisfies $Y_{j+1}=(3^{w_j}Y_j+w_j)/2$. The parity word has independent fair digits. With $0<\theta<1$, subadditivity and independence give
$$
  \mathbb E Y_{j+1}^\theta\le
  \frac{1+3^\theta}{2^{1+\theta}}\mathbb E Y_j^\theta+2^{-1-\theta}.
$$
The coefficient is strictly less than one by strict concavity. Thus $\sup_h\mathbb E\sqrt{Y_h}<\infty$. Call a word good if $Y_h\le h^6$. The probability of a nongood word is $O(h^{-3})$; the probability of a word in a class with fewer than half good members is at most twice as large. For fixed $g,t$ each good word gives a different integer address $a=R_g(t-Y_h)$ in an interval of length $R_g h^6$. A class with a good majority has at most $2(1+R_g h^6)$ members. Borel–Cantelli gives the lower and upper bounds simultaneously eventually. By the strong law $R_{g_h}$ grows exponentially for almost every $x$. Taking logarithms proves the formula. Conditional on its class a uniform word has uniform rank in the sorted list of raw addresses. Except for probability at most $2h^{-2}$, each one-sided count including the address itself is at least $J_h/h^2$. This gives both signed versions by the same summability argument.

**PROVED.** The earlier constant $1/\gamma=4.8188416793\ldots$ is sharp in the directional sense
$$
 \liminf_{\substack{\ell(d)\to\infty\\(x\oplus d)-x>0}}
     \frac{\ell(Q(x)\oplus Q(x\oplus d))}{\ell(d)}
      =\frac1\gamma\quad\text{for Haar-almost every }x .
$$
The lower bound is the one-sided estimate in the edit-mass theorem. For the upper bound there are $2^{\gamma h+o(h)}$ admissible upward masks at the cutoff $h$. Fewer than $2^k$ positive masks have bit length at most $k$, so some admissible mask has length at least $\gamma h-o(h)$. Its output length is at most $h$. This identifies the minimal asymptotic stretching when the input move can be chosen at the given address. The same proof does not establish equality for the successive iterates of one fixed edit.

**PROVED using the classical random-walk limit theorems.** Let $L_h=\log_2 J_h$, $\sigma=(\log_2 3)/2$. Then $(L_h-\gamma h)/(\sigma\sqrt h)$ tends in law to a standard normal, and almost surely
$$
 \limsup_h\frac{L_h-\gamma h}{\sigma\sqrt{2h\log\log h}}=1,
 \qquad
 \liminf_h\frac{L_h-\gamma h}{\sigma\sqrt{2h\log\log h}}=-1 .
$$
The same limits hold for both one-sided counts. The uniform path error up to time $h$ is almost surely $O(\log(h+2))$, so their centered, diffusively scaled paths have the **same joint Brownian limit**, with their coordinates equal. Indeed all three differ by this error from $-(\log_2 3)(g_j-j/2)$ at time $j$. [Classical invariance principle](https://encyclopediaofmath.org/wiki/Donsker_invariance_principle) · [Law of the iterated logarithm for the simple walk](https://pi.math.cornell.edu/~jerison/math6710/notes20.pdf)

## How much information does the ternary endpoint carry?

**PROVED.** For the uniform $h$-bit parity word, in bits of Shannon entropy,
$$
  \gamma h-H(g)\ \le\ H(w\mid g,t)=\mathbb E\log_2 J_h
                       \ \le\ \gamma h+C .
$$
The lower bound uses $H(t\mid g)\le\mathbb E[g]\log_2 3$. For the upper bound reveal the extra nonnegative integer $K=\lfloor Y_h\rfloor$. Its entropy is bounded uniformly in $h$: comparison with the probability proportional to $(1+K)^{-2}$ bounds its entropy by a constant plus $2\mathbb E\log_2(1+K)$, which is bounded by the fractional moment above. At fixed $K,g,t$ there are at most $1+R_g$ possible integers $a$ by the interval formula. Finally $\mathbb E(1/R_g)=1$, since $\mathbb E3^g=2^h$. Jensen gives $\mathbb E\log_2(1+R_g)\le\mathbb E\log_2 R_g+1=\gamma h+1$. This proves the entropy estimate. Equivalently, the expected relative entropy of the conditional endpoint law from uniform on $\{0,\ldots,3^g-1\}$ is at most $H(g)+C=O(\log h)$. The potential ternary endpoint space has exponentially many entries; its average information deficit grows at most logarithmically.

The integer replay below constructs all address classes at the specified widths and checks equality of affine sections by evaluating them at two raw tails. The fluctuation and information bounds are theorems on all widths. [Exact replay](edit_class_size.py)

For the Haar-random binary-tree automorphism used as the plane-survival benchmark, the same class size equals **one** almost surely for every finite cutoff at almost every address. Indeed after distinct input prefixes separate, each next output difference bit contains the XOR of fresh, independent child swaps. Their infinite tail has probability zero of being eventually zero. Integrate over the input address and take the countable union over its nonzero finite edits. This gives a qualitative observable distinguishing the deterministic parity code from the random tree even while their finite plane counts grow at comparable observed rates. [Random-tree model](RANDOM-TREE.md)

## The typical move chosen inside the observed class

**PROVED.** First draw a single Haar address $x$. At each $h$ choose $d_h$ uniformly from its $J_h(x)$ finite masks, including zero, with any coupling of these choices across widths that preserves the conditional marginals given $x$. Put $s_h=Q(x)\oplus Q(x\oplus d_h)$ and $\ell(0)=0$. Almost surely
$$
   \ell(d_h)=h-g_h\log_2 3+O(\log h),\qquad
   h-O(\log h)\le\ell(s_h)\le h .
$$
Hence the joint length ratio tends to $1/\gamma$ in this sampling experiment, and the input lengths inherit the centered Gaussian and iterated-logarithm fluctuations above. Sampling a raw mask uniformly before seeing its image is a different experiment, with a heavy completion-time tail. [Forward sampling](EDIT-TAIL.md)

Write $a,b$ for the canonical raw residues of the source and selected address. Each member of a class selects another member uniformly, so $b$ is marginally uniform in the $h$-bit window, just as $a$ is. Summability of the moment tail gives $Y_h(a),Y_h(b)\le h^6$ eventually, hence $|a-b|\le R_g h^6$. Conversely, outside the summable small-class events, $J_h\ge R_g/h^4$. For a fixed source, at most $2R_g/h^8+1$ integers are within $R_g/h^8$ of it. The conditional probability of such a short gap is $O(h^{-4})+h^4/R_g$, summable for typical $x$ since $R_g$ grows exponentially. The conditional Borel–Cantelli bound therefore makes $\log_2|a-b|=\log_2 R_g+O(\log h)$.

To pass to XOR length, at each possible highest differing bit $k-1$ a pair straddles the midpoint of a dyadic block of length $2^k$. For a uniform source the probability that a member of the opposite half is within $2^k/h^4$ is at most $2/h^4$ at this scale: if the threshold is below one no positive gap qualifies, otherwise at most $2\lfloor2^k/h^4\rfloor$ positions qualify. A union bound through $h$ scales is summable in $h$. Thus for almost every $x$ and all large $h$, simultaneously for all $b\ne a$, $|a-b|<2^{\ell(a\oplus b)}\le h^4|a-b|$. This proves the input-length formula.

Finally $\Pr(\ell(s_h)\le h-j\mid x)=J_{h-j}(x)/J_h(x)$ by nesting. Take $j=\lceil C\log(h+2)\rceil$. For any fixed $1/2<p<1/\log_2 3$, a binomial tail bound makes $g_h-g_{h-j}\le pj$ eventually almost surely if $C$ is sufficiently large. Then $R_{g_{h-j}}/R_{g_h}$, with each scale computed at its own width, is at most $2^{-(1-p\log_2 3)j}$. The class-size bounds multiply this by at most $O(h^{10})$. Increasing $C$ makes the conditional probabilities summable. This proves the output-length formula without assuming independence across selected moves.
