# One erroneous Nim bit on an interlaced Collatz plane

Take a uniform ordered raw XOR-zero quartet on $H$ bits and apply the same affine Collatz code $F(x)=Q(ax+b)$ at every corner, with $a$ odd. Write $D$ for the XOR of the four outputs. All masses below are probabilities multiplied by $2^H$ (ordered triple counts divided by $4^H$). A named output repair replaces one specified output by its XOR with $D$, so that the four repaired words form a plane. The other three outputs determine that repair. A rectangle means a nondegenerate plane with a nonzero low direction and a nonzero high direction separated at some bit cut.

**PROVED.** Let $L_H=2^H\Pr[\operatorname{wt}(D)=1]$. Let $I_H$ retain just those such triples which are interlaced in raw addresses and in the output plane for **each of the four repairs**. Uniformly in the affine parameters,
$$
                 0\le L_H-I_H=O(\sqrt H).
$$
For the native map and each fixed $Q((x-z)/s)$ with $s$ a positive odd integer and $z$ an integer, the error is $O_{s,z}(H^{0.353348})$. In particular $I_H/H^2\to11/6$ is equivalent to the original native conjecture. Moreover, for $0\le u<v\le1$, within error positions $uH<j\le vH$ the interlaced mass has normalized lower limit at least
$$
 \liminf_{H\to\infty}\frac{I_H((uH,vH])}{H^2}
  \ \ge\ (v^2-u^2)\frac32(1+\|K_Q\|_{\rm HS}^2)
  \ \ge\ (v^2-u^2)\frac{119890499205975}{70368744177664}.
$$
The final coefficient is $1.7037464659\ldots$. The proposed $11/6=1.833333\ldots$ would require controlling the rest of the interlaced mass. [One-error equivalence](RATIONAL-DOMINANCE-TENSOR.md) · [Zero-error cut bounds](INTERLACED-PLANES.md) · [Native finite-edit lower bound](NATIVE-SLOPE-KERNEL.md)

## The exact transfer at the first error

For a nondegenerate binary plane its three nonzero directions are the XORs from any one corner. Exactly one has largest 2-adic valuation $r$. A cut is possible precisely when one direction is $<2^r$. At most one direction fits there: if two did, so would their XOR. This unique short direction specifies a matching of the four labeled corners. For a lift of such a plane by one bit, a rectangle persists exactly when this matching acquires zero difference at the new bit. No nondegenerate interlaced prefix can later become a rectangle, since its three direction valuations are already fixed. A newly nondegenerate plane has two distinct paired low addresses and a distinguished direction $2^r$ in its new top bit; it is always a rectangle.

Choose the raw side, or choose the output side with one fixed repair. Denote its zero-error rectangle mass at width $h$ by $R_h$ and set $R_0=0$. Write $b_j$ for the rectangle mass born with its first error at the top bit of width $j$. With $A_j=3(1-2^{1-j})$ one has
$$
 b_j=R_{j-1}-R_j+A_j,\qquad
 2^H\Pr[D=2^{j-1},\ \text{chosen side is a rectangle}]
                  =2^{j-H}b_j\qquad (1\le j\le H).
$$

Indeed, for a fixed low raw quartet the three independent new raw bits have eight equiprobable assignments, and the fourth is determined by XOR. The top output bits are the corresponding raw bits plus fixed corner signs, so the next syndrome bit is deterministic on this prefix. After the named repair, the upper output quartet is again uniform in the even-parity coset. If the low side was already a rectangle, exactly half the lifts keep its unique short matching regardless of the verdict. This contributes normalized factor one when combining both outcomes. A degenerate low quartet can never emit an error at its next bit: the affine-section parity signs cancel in pairs. At low width $j-1$ with $n=2^{j-1}$ there are $3n(n-1)$ ordered triples with two distinct paired words. Four of their eight lifts separate the pairs. They produce rectangles on both sides, of normalized mass $A_j$. Removing $R_j$ leaves exactly the displayed $b_j$.

After birth, conditional on the complete lower syndrome and all labeled pairwise raw/output differences, the next syndrome bit is fair as long as the present syndrome has odd weight. This is the common-top-bit involution of the [arithmetic grading](RATIONAL-DOMINANCE-TENSOR.md#odd-weight-output-errors-have-a-constant-normalized-count-in-the-native-problem). The rectangle event is measurable from those differences. Conditional on any lower word realizing a passing next verdict, half of its eight fresh lifts keep the short matching. The joint conditional probability is $1/4$, giving the normalized factor $1/2$ per step. When **both** sides are rectangles with *different* short matchings, their two required differences are independent linear forms on the uniform even raw quartet, even after the output signs are added. The normalized retention factor with no second error is then $1/4$ per additional bit.

In the output at the erroneous bit precisely two named repairs can retain a cut if any can. Before it the plane must be a rectangle and its short matching pairs the corners. At birth one pair's upper difference is one and the other's is zero. Only an endpoint of the former pair can be repaired to preserve the matching. Those two repairs now live or die together, since the differences in all later bits are unchanged by which endpoint was repaired. Symmetry therefore gives twice the specified-repair mass for the event that **some** repaired output has a rectangle. A nonzero syndrome guarantees that the three unchanged outputs are distinct at full width. Thus raw or repaired degeneracy does not escape this accounting.

Since $0\le b_j\le R_{j-1}+A_j$, the preceding geometric factor sums to the same order as the largest $R_j$ for $j\le H$. Applying the known zero-error bounds on the two sides proves the asserted error estimate. A second positive description marks a one-error quartet already interlaced on both sides **before** the first error. This property persists under every continuation and repair. Its missing mass at position $j$ is bounded by twice the zero-error separated or degenerate mass at width $j-1$, hence by $O(j^{0.353348})$ for fixed native/rational sections. Summing these looser birth-time bounds still preserves the quadratic coefficient.

## Where the first error occurs on an actual cut

On the raw side, or the repaired output side, the total mass of rectangles with *any* syndrome is
$$
                  S_H=\sum_{j=1}^H A_j=3(H-2+2^{1-H}).
$$
Indeed ignoring the syndrome lets every previous rectangle keep exactly its normalized mass in the lifts, and the only new rectangles come from the paired deposits just counted. The same proof works for every prefix-tree permutation. For $H\ge2$ choose uniformly from this rectangle set and let $T$ be the first erroneous bit ($H+1$ if absent). For $1\le k\le H$ the exact distribution is
$$
                     \Pr[T\le k]=(S_k-R_k)/S_H .
$$
Each first-error rectangle at $j\le k$ has its normalized mass preserved in every further unrestricted lift; summing the $b_j$ telescopes. Consequently $T/H$ converges to the uniform law. For the fixed native/rational sections the Kolmogorov error is $O(H^{-0.646652})$. The first width $B$ at which the quartet is nondegenerate has distribution $\Pr[B\le k]=S_k/S_H$ under the same sampling. One has $T>B$ and $\mathbb E[T-B]=\sum_{k=1}^H R_k/S_H$. An error on a typical rectangle thus comes within $O(H^{0.353348})$ bits in expectation of the first nondegenerate prefix.

At a fixed lag $l\ge0$ between the single error and the last bit, the mean normalized rectangle mass over widths $h=1,\ldots,H$ tends to $3\,2^{-l}$. This follows by summing $2^{-l}b_{h-l}$ and using $R_H=o(H)$. The mean with the error allowed anywhere tends to **6** on either named side, and **12** for the event that some output repair retains a cut. Indeed the sum over widths is $2\sum_{j\le H} b_j-\sum_{j\le H}2^{j-H}b_j$, whose second term is sublinear. These are width-averaged limits. They do not require pointwise convergence of $R_j-R_{j-1}$.

## A positive lower bound in each macroscopic window

Write $E_i=2^i\Pr[D_i=0]$ and $M_j=2E_{j-1}-E_j$. Let $p_k^*$ be the largest survival probability for one affine section at width $k$. Conditional on any passing low tuple, the upper tuple is tested on four affine sections. Four-factor Hölder bounds its success probability by $p_k^*$, and the uniform block estimate gives $p_k^*\to0$. Therefore $2^{-k}E_{i+k}\le p_k^*E_i$. Telescoping the $M_j$ now gives a finite positive certificate
$$
      (1-p_k^*)E_i\ \le\ \sum_{l=1}^k2^{-l}M_{i+l}
                           =E_i-2^{-k}E_{i+k} .
$$
Sum over $\lceil uH\rceil\le i\le\lfloor vH\rfloor-k$. Each coefficient of any $M_j$ is at most one. The exact odd-syndrome transfer identifies these $M_j$ with one-error masses at width $H$. The lower bound for $E_i/i$ from the three-pairing kernel then gives $(1-p_k^*)(v^2-u^2)\,3(1+\|K_Q\|_{\rm HS}^2)/2$ in the lower limit. Take $k\to\infty$, and subtract the proved subquadratic cut mass. If the kernel norm is infinite one first uses arbitrary finite lower coefficients. [Four-section block estimate](SLOPE-TRANSFER.md)

More generally, mark a specified direction by any nonnegative cylinder function $f$ of its low raw/output difference pair, already visible below $i$. Use the original output difference before repair; for $j$ above that cylinder there is no change in its low value. The common-flip involution preserves $f$. The two telescoping identities and the conditional block bound therefore hold with the same mark. The window lower bound becomes $(v^2-u^2)/2$ times the marked lower coefficient from the [two-mask measure](NATIVE-SLOPE-KERNEL.md#a-measure-for-the-two-masks-of-a-direction). This gives joint lower bounds in first-error time and in low-bit geometry, without assuming independence or the conjectured scalar limit.

**FINITE-EXACT.** Enumerating every nondegenerate unordered raw plane through eight bits, then weighting its 24 orderings, verifies both side recursions, every possible first error position, the two-repair rule, and the different-matching transfer. At width eight the ordered one-error counts with raw cut, named output cut, and both cuts with different matchings are (318816,319584,41904) for native, (286944,279264,48624) for denominator nine at offset two, and (312192,317184,47136) for denominator 27 at offset 14. Reproduce with `python3 -B interlaced_one_error.py 8` here. [Exact verifier](interlaced_one_error.py)

**An arithmetic obstruction to deducing $11/6$ from shape alone.** The entire cutoff argument, the inheritance of interlacing, and the geometric waiting law hold for both rational rivals. The finite-atom lower coefficients for $E_h/h$ there are at least $3(1+20622697588/4^{17})>6.60$ for $(x-2)/9$ and $14396449965/2147483648>6.70$ for $(x-14)/27$. The same block smoothing and removal of all cuts prove that their double-interlaced one-error lower coefficients exceed **3.30** and **3.35**, respectively. Thus these shared geometric and renewal properties cannot force a universal coefficient $11/6$. The native transfer needs the arithmetic distribution of the still-interlaced passing prefixes. [Exact complete terms for both competitors](AFFINE-CHALLENGERS.md#where-the-rational-winner-gains-its-full-energy) · [Rational lower-bound theorem](RATIONAL-DOMINANCE.md)
