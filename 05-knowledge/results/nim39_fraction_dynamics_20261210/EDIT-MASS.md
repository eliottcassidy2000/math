# The infinite Collatz edit operator is compact, has spectrum zero, and increases the last differing bit

Let $T(x)=x/2$ for even $x$ and $(3x+1)/2$ for odd $x$, and write $Q$ for its binary parity itinerary on $\mathbb Z_2$. For positive ordinary finite XOR masks $d,s$, define
$$
 K(d,s)=\Pr_x[Q(x\oplus d)=Q(x)\oplus s],\qquad \ell(n)=1+\lfloor\log_2 n\rfloor,
$$
using Haar probability. The reverse column mass $\alpha_s=\sum_d K(d,s)$ measures how often an $s$-edit decodes to a finite raw edit. Row sums are at most one by disjointness and equal one using the repository's qualitative equal-time coalescence theorem. The norm and support arguments below need only the upper bound; the statements about eventual finite forward edits use the equality. [THM-4581, Haar coalescence](../../../01-canon/theorems/THM-4581-haar-coalescence-affinely-related-collatz-orbits-merge-almost-surely.md) · [Prior offset dictionary](TAIL-EDITS.md) · [Two-flip atoms](TWO-FLIPS.md)

## Two raw bits are determined by an affine endpoint

**PROVED.** $K(d,s)>0$ implies $\ell(s)\ge\ell(d)+2$. The gain of two is attained at every input length, for example by $d=2^k,s=5\cdot2^k$ with probability $2^{-k-2}$.

For a word $w$ of length $r$ and weight $g$ with ones at $i_1<\cdots<i_g$, set
$$
 B_w=\sum_{j=1}^g 2^{i_j}3^{g-j},\qquad u_w=B_w/3^g .
$$
If its canonical raw residue is $0\le a<2^r$, write $t=T^r(a)$. The affine equation is $2^r t=3^ga+B_w$. The maps preserve nonnegativity and strict negativity separately. Applying the same affine section at $a-2^r<0$ gives $0\le t<3^g$. Two parity words with the same remaining tail can decode to a finite XOR only if their weights agree and their offsets are congruent modulo $3^g$, by the reverse dictionary. Congruent endpoints therefore already coincide, because both belong to $[0,3^g)$. The two decoded inputs then have *identical high raw tails beyond bit $r-1$*, on every such pair of cylinders.

For $r\ge2$, write $a=2^{r-2}b+a_0$. After $r-2$ steps its value is $3^h b+t_0$ with $0\le t_0<3^h$. The normalized offsets $u_v$ for its final two-bit word $v$ are $0,1/3,2/3,5/9$. Thus
$$
    4t/3^g=b+(t_0+u_v)/3^h,qquad
    b=\lfloor 4t/3^g\rfloor .
$$
Equal weights and equal endpoints force the top two raw bits to coincide as well. At lengths one or two there is consequently no nonzero finite reverse edit (for one bit the weights already differ). The explicit sharp family follows from [the two-flip formula](TWO-FLIPS.md). Intersecting the conull sets over all finite masks and all iterates of the Haar-preserving $Q$ shows that for almost every $x$ and every $d>0$ the last differing bit of the pair $Q^n(x),Q^n(x\oplus d)$ lies at least $2n$ positions above its initial index. This uses the same two addresses through all iterations.

## A quantitative mass escape for every raw mask

**PROVED.** Put $\gamma=1-(\log_2 3)/2$ and $\gamma^{-1}=4.8188416793\ldots$. For each fixed $0<\lambda<\gamma^{-1}$ there are positive $c,C$ such that for *every* $d$ of length $k$,
$$
       \sum_{\ell(s)\le\lambda k} K(d,s)\le C e^{-ck}.
$$
The exact exponent $\gamma^{-1}$ is the range of this lower bound. The typical scale of completion may be larger.

The length-$k$ low raw residues $a$ and $a\oplus d$ are in opposite halves of $[0,2^k)$. Their ordinary difference is exactly that of the two 2-adic inputs, since their high raw tails agree. A gap of size at most $L$ requires $a$ to lie within $L$ of the midpoint, with probability at most $(2L+2)/2^k$, uniformly in $d$. If the full output edit has length at most $r$, equal weights and equal endpoints imply $|a-(a\oplus d)|=|u_v-u_w|$, where $w,v$ are the length-$r$ parity words. Each is marginally a sequence of independent fair bits. For $0<t\le1$, subadditivity of the $t$-power gives
$$
 \mathbb E u_w^t\le\frac{3^{-t}}2\sum_{i<r}
       \left(2^t\frac{1+3^{-t}}2\right)^i .
$$
Indeed the summand at bit $i$ is $2^i/3^{1+g_i}$ if that bit is one, with $g_i$ binomial $(i,1/2)$. The base of this geometric sum is bigger than one and the derivative of its base-two logarithm at $t=0$ is $\gamma$. Choose $\eta,t>0$ so that $\lambda\log_2(2^t(1+3^{-t})/2)<t(1-\eta)$. Set $L=2^{(1-\eta)k}$ and $r=\lfloor\lambda k\rfloor$. Markov on the two marginals and the midpoint bound give exponential decay.

There is a simultaneous one-sided consequence. For a single Haar $x$, all finite edits to $y=x\oplus d$ with the ordinary integer difference $y-x>0$ satisfy
$$
   \liminf_{\ell(d)\to\infty}\frac{\ell(Q(y)\oplus Q(x))}{\ell(d)}\ge\gamma^{-1}
$$
almost surely, with the limit inferior restricted to these edits. These are the incoming legal alterations for a Nim move that lowers the highest changed raw bit. For each $\eta>0$ the bad midpoint neighborhoods have summable probabilities over $k$, independently of which $d$ is chosen. For the one parity word of $x$ the strong law gives $\log_2(1+u_{Q_r(x)})/r\to\gamma$: for all large $i$ the number of preceding ones is $(1/2+o(1))i$, and the last one before $r$ lies at $r-o(r)$. When $y>x$ the signed identity reads $y-x=u_w-u_v\le u_w$ with $w=Q_r(x)$. These two bounds and the qualitative forward-finiteness theorem prove the result.

**PROVED.** A second aggregate estimate which counts all possible incoming finite edits is
$$
  1+\sum_{0<s<2^r}\alpha_s\le(4/3)^r.
$$
The term 1 is the zero edit. In a reverse bucket of equal weight and equal fractional part of $u_w$, the scaled offsets are distinct (the affine formula recovers the raw residue) and separated by positive integers. For bucket size $b$, $b^2\le b+2\sum_{w\text{ in bucket}}u_w$. Sum over buckets and divide by $2^r$. Fair digits give $\mathbb E u_w=((4/3)^r-1)/2$ exactly by the preceding sum at $t=1$. This improves the earlier worst-diameter count and does not use a restriction on the Hamming weight.

## Uniform decay in sparse parity masks

**PROVED.** For each fixed positive weight $W$, the column masses $\alpha_s$ decay exponentially in $r=\ell(s)$, uniformly over masks of weight at most $W$. More quantitatively for weight $w\ge1$ and $r\ge4\cdot3^w$ one has $\alpha_s\le C\exp(-c r/3^w)$ with absolute positive constants. Thus even the *first* mass satisfies
$$
 \sum_{s:\ \operatorname{wt}(s)\le c_0\log\ell(s)}\ \sum_d K(d,s)<\infty
       \qquad(0<c_0<1/\log3),
$$
using natural logarithms. Almost every raw address has only finitely many finite edits with output weight this small, by summing indicators. In particular the number of changed parity bits tends to infinity along every sequence of distinct finite input masks at that address.

Mark the $w$ changed parity bits in the word. Each mark has a common gap before it of length $L_i$ (the first may start at zero), and a suffix of length $b_i$ starting at that mark. The suffix is nonempty and ends at the last mark. Choose the first gap for which $L_i\ge2b_i$. Such a gap exists and has $L_i\gg r/3^w$ in the stated range: if $R_i=L_i+b_i$ then $b_i=1+R_{i+1}$ with $R_{w+1}=0$. At any prior failed gap $R_i+2\le3(R_{i+1}+2)$. If all gaps failed this would give $r+2\le2\cdot3^w$. Use the same inequality through the first successful gap and $L_i\ge2R_i/3$ there. Denote its length by $L$ and the suffix length by $b$.

Condition on the two suffix values $t,t'$, keeping the common gap word $v$ uniform. Let $h=\operatorname{wt}(v)$ and $e,e'$ be the suffix weights. Put $e_0=\min(e,e')$. If the full words qualify for a finite reverse edit, their common weight is at least $h+e_0$. The offset-concatenation identity $B_{ab}=3^{\mathrm{wt}(b)}B_a+2^{|a|}B_b$ implies the necessary congruence
$$
 3^{h+e_0}\mid (3^e-3^{e'})B_v +2^L(B_t-B_{t'}).
$$
Earlier parts of the two words have disappeared modulo this power, independently of how many previous bits were changed. If $e\ne e'$, the coefficient of $B_v$ has exact 3-adic valuation $e_0$. Hence at each weight $h$ the allowed $B_v$ belong to at most one residue class modulo $3^h$. Such a class contains at most $2^{L-h}$ gap words, since its distinct $u_v$ are spaced by integers in $[0,2^{L-h})$. The probability is at most $\Pr[h<L/4]+(L+1)2^{-L/4}$. If $e=e'$, the suffixes differ and have distinct offsets. The congruence requires $3^h\le|B_t-B_{t'}|/3^e<2^b$, so $h<b\log_3 2\le (L/2)\log_3 2$. In both cases the binomial lower tail is exponentially small in $L$ since $(\log_3 2)/2<1/2$. This proves the claim. Finally the number of masks of length $r$ and weight at most $c_0\log r$ is $\exp(O((\log r)^2))$, dominated by $\exp(-c r^{1-c_0\log3})$.

## A two-bit ternary obstruction when suffix weights disagree

**PROVED.** For any even positive weight $w$,
$$
      \alpha_s\le (3/4)^{\max(0,w/4-1)}.
$$
In particular for every $0<\varepsilon<\log(4/3)/(4\log3)$ one has $\sup_{\ell(s)\ge r}\alpha_s=O_\varepsilon(r^{-\varepsilon})$. This assertion concerns reverse *finite* edits; nonfinite reverse branches are excluded.

Read the two parity words from their most significant bit toward zero. Every pair of corresponding suffixes $u,v$ of weights $g,h$ must satisfy $3^{\min(g,h)}\mid B_u-B_v$ if the complete pair is compatible. Indeed, earlier parts contribute two multiples of $3^{\min(g,h)}$ and a common unit power of two multiplies this offset difference. Suppose the letters seen so far pass the test and their weights differ. Call the smaller-weight word $u$, so $g<h$, and write $C=(B_u-B_v)/3^g$. Prepending one bit $a$ to $u$ and the prescribed paired bit $a'$ to $v$ changes the **unnormalized** difference to
$$
    2(B_u-B_v)+3^g a-3^h a'.
$$
The bit $a$ is fair conditional on all the suffix bits, even if $u$ is the edited member (its identity has already been determined from the suffix). If $a=1$, the new minimum weight is $g+1$, so compatibility requires $2C+1\equiv0\pmod3$, or $C\equiv1\pmod3$. If $a=0$, the smaller side stays strictly smaller and the new residual is congruent to $2C\pmod3$. Consequently when $C\not\equiv1$ the next bit 1 already kills the branch with probability $1/2$. When $C\equiv1$, the next two bits 0 then 1 on the smaller side kill it with probability $1/4$. The orientation of the smaller side cannot change on this specified zero step. Thus uniformly conditional on the past, survival of the next two bits from an unequal-weight state has probability at most $3/4$, regardless of the mask on those bits.

For a suffix with an odd number of marked positions, the difference of its two weights is odd and the state is unequal. These locations are determined by the mask alone. After reading the first, third, and each subsequent odd-indexed marked bit from the high end, there are $w/2$ distinct candidate suffix lengths with odd mark count. At most one ends with fewer than two unread bits, since the last selected mark is followed by at least one more mark. Discard it when necessary. Greedily keep the earliest available two-bit window and skip any overlapping next one. At least $(w/2-1)/2$ disjoint windows remain. Conditional expectation along these deterministic windows multiplies their survival bounds; a previously failed suffix already contributes zero. This proves the claimed (slightly rounded) inequality. Odd weights have $\alpha_s=0$ by the full weight test. Given the stated $\varepsilon$, choose $c_0<1/\log 3$ with $c_0\log(4/3)/4>\varepsilon$. At $w<c_0\log r$ the common-gap bound is stretched exponential in $r$, and at larger $w$ the two-bit estimate implies $O(r^{-\varepsilon})$.

## A compact operator with zero spectrum

**PROVED.** On $\ell^2(\mathbb N_{>0})$ the operator with matrix $K$ is compact and quasinilpotent. In particular $\lim_{n\to\infty}\|K^n\|^{1/n}=0$. These powers describe independent successive sampling of the edit transitions. The deterministic iteration result above has its own proof.

Rows sum to at most one, and the two-bit obstruction gives column sums $O_\varepsilon(r^{-\varepsilon})$ beyond length $r$, for every fixed $0<\varepsilon<\log(4/3)/(4\log3)$. The Schur bound after deleting the first $2^r-1$ columns is therefore $O_\varepsilon(r^{-\varepsilon/2})$ in operator norm. This proves compactness by finite-rank approximation. The transpose moves every input to strictly higher bit lengths. If it had a nonzero eigenvalue, the smallest nonzero coordinate of an eigenvector would receive no contribution from earlier coordinates, a contradiction. Compactness excludes any nonzero spectral value; the spectral-radius formula gives the assertion on powers. A compact stochastic edit matrix can thus have rapidly vanishing $\ell^2$ powers while preserving the total mass of a forward probability distribution.

**PROVED.** The resampled kernel has $K^2(1,17)=1/64$, while the actual two-iterate entry $\Pr[Q^2(x\oplus1)=Q^2(x)\oplus17]$ is zero. The two-bit delay forces an intermediate edit of width three, and its valuation zero and even weight leave only 5 at that width. The first step has probability $1/4$ and requires the adjacent raw pair $\{4,5\}$ modulo 8. Its parity images have unordered residues $\{1,4\}$ modulo 8. For the second step the only qualifying unordered raw pair of difference 5 and itinerary difference 17 modulo 32 is $\{16,21\}$, of probability $1/16$. Its residues are $\{0,5\}$ modulo 8, disjoint from the first image. Each separate transition has positive mass, and their residue requirements cannot be met by the same intermediate pair. The replay tests all 32 prefixes for the second statement.

**FINITE-EXACT; OPEN for the total squared norm.** These are squared Hilbert–Schmidt norms with *all raw rows* and parity columns $0<s<2^r$. For each pair of distinct $r$-bit raw addresses $a,b$ with equal $T^r$ and equal odd count, add two ordered occurrences to the cell $(a\oplus b,Q_r(a)\oplus Q_r(b))$. The exact atom is its count divided by $2^r$. The two-bit delay accounts for all omitted raw rows automatically. The truncated norms increase to the full norm squared, possibly infinite.

| $r$ | Nonzero cells | Sum of squared cell counts | Squared norm |
|---:|---:|---:|---:|
| 4 | 3 | 24 | 0.0937500000 |
| 8 | 84 | 8,544 | 0.1303710938 |
| 12 | 2,436 | 2,263,520 | 0.1349163055 |
| 16 | 78,272 | 582,786,324 | 0.1356905149 |
| 17 | 188,022 | 2,332,064,648 | 0.1357440283 |

The denominator in the third column's conversion to the fourth is $4^r$. The data and the proved sparse-mask summability leave open whether the full matrix is Hilbert–Schmidt. The finite-horizon plane energy includes pairs whose sections still differ at the horizon and is a different statistic. [Exact replay](edit_mass.py) · [Finite-horizon energy and forecasts](RANDOM-TREE.md)

Run `python3 -B 05-knowledge/results/nim39_fraction_dynamics_20261210/edit_mass.py` from the repository root.

## An inverse-tree bound sums an entire cone of input and output lengths

**PROVED with a finite-exact block constant.** Put $\rho=628^{1/19}$. For all $k\ge1,j\ge0$,
$$
 \begin{aligned}
 \sum_{\ell(d)=k,\ \ell(s)\le k+j} K(d,s)
    &\ll 6^j (\rho^2/2)^k,\\
 \sum_{\ell(d)=k,\ \ell(s)\le k+j} K(d,s)^2
    &\ll 12^j (\rho^3/4)^k .
 \end{aligned}
$$
Hence the first mass summed over *all* $d,s$ with $\ell(s)\le(1+\delta)\ell(d)$ is finite for every $0\le\delta<\log(2/\rho^2)/\log6=0.0083633\ldots$. Its squared mass is finite for $0\le\delta<\log(4/\rho^3)/\log12=0.1485171\ldots$. These cones include masks of every possible weight. The argument leaves open the squared mass at later output lengths.

Write $P_n(z)$ for the number of integer preimages of the integer $z$ under $T^n$. A word of length $n$ and weight $g$ supplies one integer preimage precisely when $z\equiv 2^{-n}B_w\bmod3^g$. The resulting number is $(2^n z-B_w)/3^g$, whose low binary residue gives exactly that word. Thus the maximum of $P_n$ is the greatest cumulative multiplicity along a path through these nested ternary residue classes. For $n=19$ the exact maximum is 628, attained at $338,992,928$. The replay enumerates all $2^{19}$ words, accumulates each residue's multiplicity, and adds the cumulative total of the nearest occupied ancestor. Each possible $z$ follows a single path whose deepest occupied node is tested; a maximal total is attained in some integer class. As a second check the program uses $P_n(z)=P_{n-1}(2z)+[z\equiv2\bmod3]P_{n-1}((2z-1)/3)$ for every class through depth seven and directly counts the depth-19 witness. Composing blocks of 19 steps gives $P_n(z)\le C\rho^n$ uniformly in every integer root. [Inverse-tree and shell replay](edit_cone.py) · [THM-5259, the accelerated inverse tree and ternary residue laws](../../../01-canon/theorems/THM-5259-the-pruned-accelerated-collatz-tree-is-a-complete-binary-tree-with-edge-lengths-1-2-3-4-determined-modulo-27-and-the-mod-3-tower-laws.md)

Set $r=k+j$, $H=2^{k-1}$, $h=j+1$. An unordered raw pair of difference of length $k$ in $[0,2^r)$ has members $cH+a,(c+1)H+b$, with even $c$ and $0\le a,b<H$. Write $t_a=T^{k-1}(a)$, $t_b=T^{k-1}(b)$, let $m_a,m_b$ be their initial odd counts, and let $v_a,v_b$ be their actual final $h$-bit words on the two full addresses, of weights $l_a,l_b$. For the output edit to have finished by $r$, both the overall odd counts and endpoints must agree. Divide the common affine endpoint by the common overall slope and multiply by $2^h$. This gives
$$
 c+(t_a+u_{v_a})/3^{m_a}
  =c+1+(t_b+u_{v_b})/3^{m_b},\qquad
 m_a+l_a=m_b+l_b .
$$
Since $t_b,u_{v_b}\ge0$ and $t_a<3^{m_a}$, it follows that
$$
  -2^h\le -u_{v_a}\le T^{k-1}(a-H)=t_a-3^{m_a}<0,
 \qquad
 0\le t_b<3^{m_b-m_a}u_{v_a}=B_{v_a}/3^{l_b}<3^h .
$$
Here $u_v<2^{h-\mathrm{wt}(v)}$ from the scaled-offset bound, so $B_v<3^h$. Thus possible low residues $a$ belong to a set $A$ of size $O(2^h\rho^{k-1})$, by counting inverse images of the negative targets; $b$ belongs to a set $B$ of size $O(3^h\rho^{k-1})$ by the nonnegative target bound. This is where the integer endpoints and the separating midpoint enter.

There are $2^j$ choices for $c$ and two orderings, so the full mass of the indicated pairs is at most $|A||B|/H$ after division by $2^r$. For a *specified* $d$ the choice of $a$ fixes $b$ at each $c$, giving a row sum at most $|A|/H$. The summed square mass is at most the maximum row sum times the full mass. Substitution proves both inequalities without any independence assumption on the low prefixes.

## Actual iterations amplify an edit exponentially in bit length

**PROVED using the cited almost-sure forward finiteness.** Given a Haar address $x$ and a nonzero finite mask $d$, set $k_n=\ell(Q^n(x)\oplus Q^n(x\oplus d))$. Almost surely, simultaneously for every such initial $d$,
$$
    \liminf_{n\to\infty} k_{n+1}/k_n\ge\gamma^{-1}
       =4.8188416793\ldots,\qquad
    \liminf_{n\to\infty}k_n^{1/n}\ge\gamma^{-1}.
$$
This concerns the same initial pair under every iteration; it does not multiply independent copies of $K$. The onset in this bound may depend on $d$.

Fix $0<\lambda<\gamma^{-1}$. The single-endpoint proof above has an exponential exceptional-set estimate simultaneously over all upward edits. More precisely there are sets $E_K$ of Haar mass $O(e^{-cK})$ such that for $x\notin E_K$, all $y=x\oplus d$ with $y-x>0$, $\ell(d)=k\ge K$, and finite edit output satisfy $\ell(Q(y)\oplus Q(x))>\lfloor\lambda k\rfloor$. In constructing $E_K$, union over $k\ge K$ the midpoint neighborhood of width $2^{(1-\eta)k}$ and the event $u_{Q_r(x)}\ge2^{(1-\eta)k}$ with $r=\lfloor\lambda k\rfloor$. Both probabilities are exponentially small by the earlier moment proof. Include the null set where any finite edit at a finite horizon has unequal slopes despite equal tails. If an upward edit completed by $r$, it would have $0<y-x=u_{Q_r(x)}-u_{Q_r(y)}\le u_{Q_r(x)}$, contrary to those two exclusions.

For fixed initial $d$ both $Q^n(x)$ and $Q^n(x\oplus d)$ have Haar marginals. By summability, almost surely neither belongs to $E_{2n}$ for all sufficiently large $n$. The strict two-bit delay gives $k_n\ge 2n+1$. Apply the upward estimate to the smaller of the two current endpoints, which are comparable since their difference is an ordinary nonzero integer. Intersect over the countably many initial $d$ and a sequence of $\lambda$ tending to $\gamma^{-1}$. The ratio bound and its root consequence follow.

**A common onset for all masks.** For $0<\delta<\log(2/\rho^2)/\log6$, the first-mass cone gives an exceptional set of Haar measure $O(e^{-cK})$ outside which *all* finite edits of width $k\ge K$, in either direction, finish above $(1+\delta)k$. This follows by the union bound over all $d$ and all $k\ge K$ in that cone. Apply Borel–Cantelli only to the one address $Q^n(x)$ with $K=2n$. Almost surely there exists a single time $N(x,\delta)$ after which $k_{n+1}>(1+\delta)k_n$ **for every initial mask $d$ at once**. The larger factor $\gamma^{-1}$ proved above has separately quantified onset times.
