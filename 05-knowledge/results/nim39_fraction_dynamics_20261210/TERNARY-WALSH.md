# The critical class mean is one Walsh frequency of a ternary transfer

For the native parity code suppose its output word has independent Bernoulli-$p$ bits. Write $\alpha_{p,s}$ for the probability that the edit by a finite parity mask $s$ decodes to a finite raw edit, and $\alpha_{p,0}=1$. Write $\alpha_s=\alpha_{1/2,s}$. For $s<2^h$ this event occurs, up to null sets, precisely when the $h$-bit words $w,w\oplus s$ share the odd count $g$ and the canonical endpoint $t$. Within that bucket all words have the same $p$-weight. [Exact classes](EDIT-CLASS-SIZE.md) · [Biased class law](BIASED-CLASSES.md)

**PROVED.** There is a probability measure $\nu_p$ on infinite Walsh sign strings such that
$$
      \widehat\nu_p(s)=\alpha_{p,s},\qquad
      D_{p,h}(\epsilon)=2^h\nu_p([\epsilon_1\dots\epsilon_h])
                 =\sum_{s<2^h}\alpha_{p,s}\chi_s(\epsilon).
$$
These nonnegative densities form a mean-one martingale for uniform signs. Their maximum is the all-plus value, exactly $\mathbb E_p J_h$. Thus $\nu_p$ has a bounded density if and only if $p>3/4$. In that region its density has an absolutely and uniformly convergent Walsh expansion, with maximum $\mathbb E_pJ_\infty$. At $p=3/4$ the zero-frequency cylinder has density between $c\sqrt h$ and $1+h/2$ for large $h$ while its local dimension is one. The Hilbert–Schmidt sufficient criterion instead asks for $\sup_h\mathbb E_\epsilon D_{1/2,h}^2=\sum_s\alpha_s^2<\infty$, equivalently an $L^2$ density of $\nu_{1/2}$. The native plane energy uses the full raw XOR labels, which this class spectrum sums out. [Exact recoding obstruction](RECODING-ENERGY.md)

For clarity, let $N_{g,t}(\epsilon)=\sum_{w\in C_{g,t}}\chi_w(\epsilon)$ be the signed sum in a bucket. Expanding the square gives
$$
        D_{p,h}(\epsilon)=\sum_{g,t}p^g(1-p)^{h-g}N_{g,t}(\epsilon)^2 .
$$
The Fourier coefficient at $s$ counts exactly the ordered pairs in the same bucket of XOR $s$, with their common word probability. Its value is stable once $s$ fits in the window, which proves the martingale and probability consistency. Parseval gives the $L^2$ formula. The all-plus maximum follows from the nonnegative coefficients; bounded densities and the moment threshold then give the $L^\infty$ statement.

## Two isometries and one ternary digit

Take $\mathcal H=\ell^2(\mathbb Z)\otimes L^2(\mathbb Z_3)$ using ternary Haar probability. Define
$$
 (Af)(g,z)=f(g,2z),\qquad
 (Bf)(g,z)=\sqrt3\,\mathbf1_{z\equiv2\ (3)}f(g-1,(2z-1)/3).
$$
Start at $v_0(g,z)=\mathbf1_{g=0}$ and recurse with fair signs
$$
   v_{h+1}=(\sqrt{1-p}\,A+\epsilon_{h+1}\sqrt p\,B)v_h.
$$
**PROVED.** $D_{p,h}=\|v_h\|^2$. Indeed both maps are isometries and reading a definite parity word of count $g$ produces the unit vector $3^{g/2}$ times its ternary endpoint cylinder $z\equiv t\bmod3^g$ in count layer $g$. Appending parity zero divides the endpoint by 2 modulo its current power of three. Appending one changes it to $(3t+1)/2$ modulo the next power. Distinct buckets are orthogonal and equal buckets give identical vectors, proving the formula by expansion. In particular, with
$$
    (Sf)(g,z)=(A^*Bf)(g,z)=\sqrt3\,\mathbf1_{z\equiv1\ (3)} f(g-1,(z-1)/3),
$$
the exact fourth-moment increments are
$$
 \mathbb E D_{p,h+1}^2-\mathbb E D_{p,h}^2
     =4p(1-p)\,\mathbb E\left(\operatorname{Re}\langle v_h,Sv_h\rangle\right)^2 .
$$
Thus the issue is square summability of correlations with a single ternary digit insertion on random signed states. The unsigned extremal state supplies the critical class mean.

## An inverse-tree estimate away from simultaneous count returns

Consider triples of independent uniform bit words $(s,w,v)$ and compare $w,w\oplus s$ and $v,v\oplus s$. To bound the width-$r$ contribution to $\sum_s\alpha_s^2$, retain triples whose highest bit of $s$ is one and whose two pairs qualify as finite reverse edits. Their probability times $2^r$ is exactly that contribution. Read the words from their highest bits downward. If a pair of suffixes has signed count difference $j$, suffix counts $g,g'$ and offset numerators $B,B'$, it must pass $3^{\min(g,g')}\mid B-B'$; put $C=(B-B')/3^{\min(g,g')}$. The offset numerator obeys $B_{ab}=3^{\mathrm{wt}(b)}B_a+2^{|a|}B_b$. Each pair must pass at *every* suffix. This gives the following bound, valid for arbitrary entering carries.

**PROVED.** Divide the descending read into full blocks of $L=57$ bits and a final partial block. Call an entrance close if both absolute suffix count differences are below $57$. The total squared-column mass contributed at all widths by successful triples with at most $0.5\%$ close entrances is finite and has an exponential width tail. More generally, for every
$$
    0<\eta<\frac{\log(2/\rho^2)}{\log(2/\rho)},\qquad \rho=628^{1/19},
$$
one can choose a fixed block width $L$ for which the same result holds with $\eta$ in place of $0.5\%$ and the close square defined by $L$. The bound also applies to the corresponding native Hilbert–Schmidt summands, since specifying equal raw XOR differences only removes pairs of witnesses. This leaves a simultaneous, positive-occupation problem for two signed count differences.

To prove it let $P_L$ be the maximum, over integer roots, of the number of $L$-step inverse Collatz words. Equivalently it bounds the number of words $u$ with $B_u\equiv z\bmod3^{\mathrm{wt}(u)}$ for any fixed integer $z$, since the common factor $2^L$ in the root convention is a ternary unit. The exact $19$-step maximum is $628$, and composition gives $P_L\le628^{L/19}$ for multiples of 19. [Inverse tree bound and replay](EDIT-MASS.md)

For a single pair orient the entering counts to have $j\ge0$, interchanging the two suffixes and the sign of $C$ if needed. Appending two new low blocks $u,u'$ requires
$$
 3^{\min(j+\mathrm{wt}(u),\mathrm{wt}(u'))}
                \mid 2^L C+3^j B_u-B_{u'} .
$$
When $j\ge L$, the smaller side's new word $u'$ must satisfy $B_{u'}\equiv2^LC\bmod3^{\mathrm{wt}(u')}$. Even conditional on the shared mask block $s$, $u'$ is a uniform word. The survival probability is at most $P_L/2^L$ uniformly in $s$.

For arbitrary $j$, average over $s$. Then $u,u'=u\oplus s$ are independent uniform words. On the branch $j+\mathrm{wt}(u)\ge\mathrm{wt}(u')$, fix $u$; at most $P_L$ words $u'$ meet the displayed congruence. On the opposite branch fix $u'$. A necessary condition is $3^j\mid B_{u'}-2^LC$, after which at most $P_L$ words $u$ satisfy their congruence with the fixed quotient as target. Thus the survival probability is at most $2P_L/2^L$ for arbitrary starting heights and carries.

The two pair experiments are independent conditional on $s$. At a nonclose entrance, use the first bound for a high pair, then average the second pair over $s$ with the second bound. The mass multiplier, including all $2^L$ possible mask blocks, is at most $q_L=2P_L^2/2^L$. At a close entrance use only the averaged one-pair test, for a multiplier at most $b_L=2P_L$. These bounds hold conditional on every observed suffix. A fixed close/nonclose pattern consequently has multiplier at most the product of the indicated factors. Counting patterns through $n$ blocks with at most $\eta n$ close entrances gives, up to a polynomial factor,
$$
  \exp\{ n[H_{\rm nat}(\eta)+(1-\eta)\log q_L+\eta\log b_L]\}.
$$
Here $H_{\rm nat}(\eta)=-\eta\log\eta-(1-\eta)\log(1-\eta)$; one may take $\eta<1/2$ throughout. At $L=57$, the upper values are $q_L\le0.851292$, $b_L\le495346304$ and the bracket at $\eta=.005$ is below $-.0286$. The final partial block costs at most $2^{L-1}$. This proves the first conclusion. For growing fixed multiples $L$ of 19, divide the exponent by $L$. Its upper limit is $(1-\eta)\log(\rho^2/2)+\eta\log\rho$, strictly negative in the claimed range. The unrestricted square sum remains open.

**FINITE-EXACT.** At width 19 the nonzero columns give $\sum_{0<s<2^{19}}\alpha_s^2=0.1644301543\ldots$ and the newly appearing shell contributes $0.0002044553\ldots$. At width 14 those values are $0.1623549759\ldots$ and $0.0009516776\ldots$. These include collisions coming from different finite raw masks, so they exceed the corresponding native Hilbert–Schmidt partial sums. [Exact finite replay](ternary_walsh.py)

## The critical Walsh density exists and is exponentially integrable

**PROVED using the critical class tail.** The spectral measure $\nu_{3/4}$ is absolutely continuous with respect to the Haar sign law. Its unbounded density $D$ obeys, uniformly in real $r\ge2$,
$$
                  c\sqrt r\ \le\ \|D\|_{L^r}\ \le\ Cr .
$$
In particular $\mathbb E\exp(\eta D)<\infty$ for some $\eta>0$, while $\mathbb E\exp(\eta D^{2+\delta})=\infty$ for every $\eta,\delta>0$.

For any $q\ge1$, the vector $(\alpha_{p,s})_s$ is the expectation of the indicator vector of the accessible output edits at a sampled address, including zero. Thus Minkowski gives $\|(\alpha_{p,s})\|_{\ell^q}\le\mathbb E J_\infty^{1/q}$. With the tail $\Pr_{3/4}(J_\infty>z)\ll z^{-1}$, the latter is $O(r)$ at $q=r/(r-1)$. Walsh Hausdorff–Young, equivalently interpolation of the $\ell^1\to L^\infty$ and Parseval bounds, gives $\|D_{3/4,h}\|_{L^r}\le Cr$. The density martingale is bounded in $L^2$ and converges to the density $D$; all the stated upper norms pass to the limit. The exponential integrability follows by the power series and Stirling. For the lower bound the all-plus cylinder has mass $2^{-h}$ under the sign law and $D_{3/4,h}$ takes value $\mathbb E_{3/4}J_h\gg\sqrt h$ there. Conditional expectation contracts $L^r$, so $\|D\|_r\gg2^{-h/r}\sqrt h$. Taking $h=\lceil r\rceil$ gives the lower bound, which rules out every indicated superquadratic exponential moment. [Critical likelihood stopping and tail law](BIASED-CLASSES.md)
