# A uniform all-width energy comparison for every fixed power-of-three denominator

**PROVED.** Let $Q$ be the Collatz parity code, $F_{r,k}(x)=Q((x-k)/3^r)$, $r\ge0$ an integer and $k\in\mathbb Z$. There are positive finite constants depending only on $r,k$ such that **at every width** $h$
$$
               c_{r,k} E_h(Q)\le E_h(F_{r,k})\le C_{r,k}E_h(Q).
$$
Thus the rational candidate, the challenger $(x-14)/27$, and the native code have the same order of growth. A proof of a linear native upper bound suffices for every fixed section in this family. If the native slope is $11/3$, each member has energy $\Theta_{r,k}(h)$. The constants here allow different limiting slopes and different finite winners. [Measured candidates](AFFINE-CHALLENGERS.md) · [Complete-edit slope lower bounds](RATIONAL-DOMINANCE.md)

The last section proves the same uniform comparison for the full family $Q(\pm3^j x+b)$, $j\in\mathbb Z$, $b\in\mathbb Z[1/3]$. The result holds simultaneously, with moment-dependent constants, for *every even* Walsh moment of order $p\ge4$. For each permutation $F_h$ of $N=2^h$ addresses write
$$
 W_F(s,t)=N^{-1}\sum_x(-1)^{s\cdot x+t\cdot F_h(x)},\qquad
 A_{p,h}(F)=\sum_{s,t}|W_F(s,t)|^p .
$$
Here $A_{4,h}=E_h$. For even $p$, $A_{p,h}/N$ is the probability that $p$ heaps with zero input Nim sum have zero output Nim sum, using independent uniform first $p-1$ heaps. This is Fourier orthogonality, including repeated heaps. [Native and mixed four-corner formula](PARITY-ENERGY.md)

## Integer addition on Walsh coefficients is a signed martingale transform

**PROVED.** For a real function on $h$ binary bits, ordinary addition by $1$ on its argument induces an operator on its Walsh coefficient vector with $\ell^4$ norm at most **3**, independently of $h$, in either direction. For ordinary addition by $c$, replace 3 by $3^{w(c)}$, where $w(c)$ is the fewest signed powers of two that sum to $c$. The same argument in $\ell^p$, $p\ge2$, has bound $(p-1)^{w(c)}$.

For a coefficient vector $a(s)$ reveal the mask bits from high to low. Let $M_j(t)=\mathbb E[a(s)\mid s_{\ge j}=t_{\ge j}]$. Thus $M_h=\bar a$, $M_0=a$ and $D_j=M_j-M_{j+1}$ are the successive martingale differences in that order. Write $\chi_I(t)=(-1)^{\sum_{i\in I}t_i}$. If $U a$ is the Walsh vector after shifting the argument by one, then
$$
       \chi_{\rm all}(t)\,(Ua)(t)
          =\bar a+\sum_{j=0}^{h-1}\chi_{>j}(t)D_j(t).
$$
Indeed the kernel from label $s$ to $t$ is $\mathbb E_x(-1)^{s\cdot(x+1)+t\cdot x}$ with addition modulo $2^h$. When the first zero of $x$ is at $j$ the lower bits of $x$ were all one and become zero, bit $j$ becomes one, and all higher bits stay as they were. Averaging the higher bits forces $s_{>j}=t_{>j}$ and leaves sign $(-1)^{s_j}\chi_{<j}(t)$. This contributes $\chi_{\le j}(t)D_j(t)$. The exceptional all-ones address contributes $\chi_{\rm all}(t)\bar a$. Multiplication by the common modulation gives the identity. The signs $\chi_{>j}$ are known before revealing bit $j$ and the modulation on the left preserves every norm.

For completeness, at $p=4$ put $V(x,y)=\frac{27}{16}(|y|-3|x|)(|x|+|y|)^3$. This majorizes $y^4-81x^4$: sixteen times the difference is
$$
       (3|x|-|y|)^2(135x^2+66|xy|+11y^2).
$$
On every line of slope $\pm1$ this function is concave. Inside an open quadrant it is affine when $|x|+|y|$ stays fixed. In the other direction its second derivative is a negative constant multiple of $|x|(|x|+|y|)$. At $x=0$ its derivative in $|x|$ vanishes, and at $y=0$ its derivative in $|y|$ is nonpositive, so the kinks preserve concavity. Apply conditional Jensen to the pair of martingales with common initial value $\bar a$ and increments $(D_j,\chi_{>j}D_j)$. Since $V(\bar a,\bar a)\le0$, the majorization gives the asserted factor $3$. The general $p$ bound uses the cited predictable-sign martingale transform inequality. Conjugation by binary complement gives the bound for subtraction. Addition by $\pm2^j$ fixes all lower bits and induces the same operator on the others, so composition proves the signed-weight assertion. [Burkholder, *Boundary Value Problems and Sharp Inequalities for Martingale Transforms*](https://doi.org/10.1214/aop/1176993220)

There is also an exact $p=4$ gain formula. Let $H_{j+1}$ be the partial transformed martingale just before bit $j$, while $M_{j+1}$ is the original partial value. Both conditional next increments are symmetric, with equal absolute values. Expanding the fourth powers conditionally and summing gives
$$
 \mathbb E|Ua|^4-\mathbb E|a|^4
 =6\sum_j\mathbb E[(H_{j+1}^2-M_{j+1}^2)D_j^2].
$$
Applying this to each output Walsh column gives the change in four-heap energy under a unit input translation (multiply the sum of column expectations by $N$ for the counting normalization). This identifies a signed correlation that an intercept comparison must control.

## Prefix rectangles and stopping at the last denominator factor

Write $x_p=2^{-(1-2/p)}$. The graph contribution to $W_F$ from a single low input prefix of length $m$, with its fixed low output prefix and free high map $H$, has $\ell^p$ norm exactly
$$
                     x_p^m, A_{p,h-m}(H)^{1/p}.
$$
Its Fourier entries are $2^{-m}W_H$ times rectangle phases, and every high frequency pair occurs $4^m$ times. For even $p$, the same rectangle's contribution to the full *unsigned tuple count* furnishes the lower bound $x_p^{mp}A_{p,h-m}(H)$ for $A_{p,h}(F)$ by retaining all $p$ inputs inside it.

Starting from $(x-k)/3^r$, stop at the $r$th odd parity, with immediate stop at zero bits when $r=0$. The suffix map then has the form $Q(z+c)$ for an ordinary integer $c$. All terminal $c$ lie in a fixed finite set. In fact if the odd positions are $j_1<\cdots<j_r$, the stop offset is
$$
       c=\left\lceil
       \frac{-k+\sum_{i=1}^r 2^{j_i}3^{r-i}}{2^{j_r+1}}
       \right\rceil .
$$
It follows by iterating the integer offset recursions for one even or odd carry. Equivalently the canonical low raw representative adds the unique residue between 0 and $2^{j_r+1}-1$ that makes the numerator divisible by $2^{j_r+1}$. In particular $|c|\le |k|+3^r+1$. For each $r\ge1$ there are exactly $\binom{m-1}{r-1}$ stopping prefixes at width $m\ge r$ because the low output parity map permutes all words. [Stopping recursions](RATIONAL-SECTION.md)

Let $B=\max_c(p-1)^{w(c)}$ over the terminal offsets. Each stopped rectangle contributes at most $B x_p^m A_{p,h}(Q)^{1/p}$ to the $\ell^p$ norm, by the translation theorem. Monotonicity $A_{p,j}(Q)\le A_{p,h}(Q)$ for $j\le h$ follows because the lower Walsh matrix is literally the block with both higher masks zero. For a prefix still waiting at width $h$, the graph consists of one point and has norm $x_p^h$. Its sum of weights over eventual stopping extensions is at least $x_p^h$, since $x_p\ge1/2$ and the eventual stop has Bernoulli probability one. Use these extensions to majorize the unfinished rectangles without adding another constant. Minkowski and the negative-binomial series yield
$$
 A_{p,h}(F_{r,k})^{1/p}\le
 B\left(\frac{x_p}{1-x_p}\right)^r A_{p,h}(Q)^{1/p}.
$$

For the lower bound take the single length-$r$ stopping word consisting of all odd outputs, with terminal offset $c_0$. Inside it, applying the inverse translation gives $A_{p,h}(F_{r,k})\ge x_p^{rp}(p-1)^{-p w(c_0)}A_{p,h-r}(Q)$ when $h\ge r$. Dropping $r$ high bits in the actual $p$-heap survival test gives $A_{p,h}(Q)\le2^r A_{p,h-r}(Q)$. Thus an explicit lower comparison constant is
$$
               2^{-(p-1)r}(p-1)^{-p w(c_0)} .
$$
For $h<r$ the same constant works because every permutation satisfies $1\le A_{p,h}\le2^h$. This proves the comparison. At $r=0$ it reduces to the integer-translation estimate.

For the two machines in the fixed-square comparison, $c_0=1$ in both. At $p=4$ the terminal translation factor $B$ is at most 3 for $(x-2)/9$, which stops at offsets 1 and 2, and at most 9 for $(x-14)/27$, which stops at 1, 2 or 3. The stopped offset probabilities in the second case are respectively $327/512,169/512,1/32$. They follow from the even successor $b\mapsto\lceil b/2\rceil$ and the odd successor $b\mapsto\lceil(b+3^{r-1})/2\rceil$ in the machine $(x+b)/3^r$. The denominator-27 competitor and the denominator-nine candidate can therefore differ on the leading constant even though all their even tensor energies have comparable size at every width.

## Sharpness of the odometer bound and its tensor powers

**PROVED using the cited sharp Haar unconditional constant.** For real Walsh coefficient vectors and every $p\ge2$,
$$
   \sup_h\|U_h(1)\|_{\ell^p\to\ell^p}=p-1,
   \qquad
   \sup_{h,\,w(c)\le s}\|U_h(c)\|_{\ell^p\to\ell^p}=(p-1)^s.
$$
These are sharp constants over coefficient inputs. A parity-code Walsh column satisfies further restrictions, so attaining either constant on Collatz remains a separate question.

For the first equality, a finite dyadic martingale has increments equal to a predictable real amplitude times the next independent fair sign. Choose a finite dyadic martingale and a predictable sequence of desired signs approaching the sharp Haar ratio $p-1$; the initial sign can be taken positive by changing the sign of the entire transform. Realize it inside the odometer formula. At each stage the actual transform sign is the parity of the mask bits already revealed. If this sign differs from the desired sign, assign amplitude zero to the next increment and reveal its independent fair bit. Continue until the sign matches; then use the desired amplitude on the next fresh bit. The waiting times are almost surely finite, the active bits are independent and fair, and the stopped pair of martingales has exactly the specified terminal law. Truncate the construction after $h$ revealed bits. The original target has finite depth and bounded amplitudes, so the truncated terminal values converge in $L^p$. Their ratio approaches the chosen sharp Haar ratio. At every truncation the previous formula realizes the transform as the single ordinary addition $U_h(1)$, up to the common modulation. [Sharp Haar constant and dyadic transfer](https://onlinelibrary.wiley.com/doi/10.1155/2013/646012)

For the second equality use one test function of $m$ physical bits approaching the first supremum and take a tensor product of $s$ copies. Separate the successive $m$-bit blocks by $b$ unconstrained buffer bits, on which the test function is constant. Add the integer having a 1 at the start of every active block. Its signed binary weight is at most $s$. Independent wraparound additions on the active blocks have exactly the product norm ratio. Literal ordinary addition gives the same function except possibly when one of the $s-1$ buffers is all ones, since a carry must traverse every bit of that buffer. This event has Haar probability at most $(s-1)2^{-b}$. For fixed $s,m$ the functions are uniformly bounded, so the physical $L^2$ error tends to zero as $b\to\infty$. By Parseval its Walsh coefficient error tends to zero in counting $\ell^2$, hence in counting $\ell^p$. The tensor-product coefficient norms are independent of the buffer length. This approaches the $s$th power of the chosen ratio, proving sharpness by the earlier upper bound.

## Every fixed power-of-three affine section has the native growth order

**PROVED.** For every $j\in\mathbb Z$, every $b\in\mathbb Z[1/3]$, either sign, and every even $p\ge4$,
$$
     A_{p,h}\big(Q(\pm3^j x+b)\big)\asymp_{p,j,b} A_{p,h}(Q)
                     \qquad\text{uniformly for all }h.
$$
This covers every actual native affine suffix, including the companion $Q(3x+2)$, as well as all integral inverse intercepts at denominator nine. The constants depend on the fixed section. Below an ordinary integer offset is *a unit modulo three* when it is relatively prime to 3.

First fix $s\ge1$ and write $U_c(x)=Q(3^s x+c)$. All integer offsets $c$ that are units modulo three have mutually comparable energies. Indeed given such $c,b$ choose $l\ge0$ with $c/2^l\equiv b\pmod {3^s}$. This is possible since 2 generates the units modulo $3^s$: repeated cubing gives $v_3(4^{3^a}-1)=1+a$, and 2 has order two modulo 3. On the unique length-$l$ raw prefix $z_0$ for which $2^l\mid 3^s z_0+c$, the first $l$ outputs vanish. The high map is $U_{b'}$ with $b'=(3^s z_0+c)/2^l\equiv b\bmod 3^s$. It is $U_b$ precomposed with an ordinary integer translation. The rectangle lower bound and the upper one-bit lift inequality give
$$
    2^l A_{p,h}(U_c)\ \ge\ A_{p,h+l}(U_c)
     \ \ge\ x_p^{lp} A_{p,h}(U_{b'})
     \ \ge\ C_{p,s,c,b}\, A_{p,h}(U_b)
$$
with $C_{p,s,c,b}>0$. Interchanging $b,c$ proves mutual comparison.

Now stop **native** $Q$ at the $s$th odd bit. Every terminal map is $U_c$ for one of finitely many integers $c$ independent of the width. In fact $c=T^m(z_0)$ for some $0\le z_0<2^m$ with exactly $s$ odd steps, so the explicit branch formula bounds $|c|\le 2\cdot3^s$. The last step is odd, giving $c\equiv 2\pmod3$. The stopping-rectangle upper bound therefore gives $A_{p,h}(Q)\ll_{p,s,b}A_{p,h}(U_b)$ for every unit $b$, since the terminal comparison uses only finitely many constants and the same convergent negative-binomial series. Conversely a single all-odd terminal rectangle at width $h+s$ gives $A_{p,h}(U_b)\ll_{p,s,b} A_{p,h}(Q)$ by the lift bound and mutual comparison. For an integer offset $c$ divisible by three, stop $U_c$ at its **first** odd bit. The terminal maps have slope $3^{s+1}$, and their integer offsets form a bounded set of units modulo 3 because the last step is odd. They have already been compared in both directions with $Q$. The same stopping upper and single-rectangle lower bounds handle $U_c$. At slope one every integral offset is covered directly by the translation theorem.

Finally clear denominators to write a positive section as $Q((3^l x+b_0)/3^r)$, $l,r\ge0$, $b_0\in\mathbb Z$. Stop at the $r$th odd bit. The new slope is $3^l$. Its endpoint is an ordinary integer: the $r$ factors of three in the affine numerator cancel the denominator, and division by $2^m$ leaves a rational with power-of-two denominator that already lies in $\mathbb Z_2$. Its ordinary size is bounded uniformly in $m$ for this finite number of odd steps, by the same branch formula. The upper and lower bounds apply once more to these finitely many integer offsets. Raw binary complement converts a negative slope into a positive slope with another intercept in $\mathbb Z[1/3]$ and preserves the Nim test exactly.

For a fixed inverse denominator $3^r$ one can allow further 2-adic intercepts quantitatively. Let $w_h(\kappa)$ be the minimum signed binary weight among integers congruent to $\kappa$ modulo $2^h$. The translation theorem and the $k=0$ comparison give
$$
 \left|\log A_{p,h}(Q((x-\kappa)/3^r))-\log A_{p,h}(Q)\right|
        \le C_{p,r}+p\,w_h(\kappa)\log(p-1).
$$
Thus $w_h(\kappa)=o(h)$ preserves both lower and upper exponential growth exponents. The stronger condition $w_h(\kappa)=o(\log h)$ preserves both polynomial growth exponents.
