# All moduli in the common successor window

**PROVED with finite certificates.** The [odd-conductor window](chan-pak-odd-conductor.md#starting-at-a-requested-answer) admits every modulus, including powers of two and arbitrary mixed products. Take either block and the same prescribed target, guard lengths and address, namely $N=2r+k+2$, $r\ge1$, $C3^{N-1}\le T\le C3^N$. The constants $C$ are 3252 for area and 4842 for diagonal. There are absolute $\delta,c>0$ such that for all sufficiently large $k$, every
$$
                1\le q\le 2^{\delta k},\qquad z\bmod q
$$
with $z$ odd if $q$ is even, at least $\gg4^k/(q\sqrt k)$ middle words produce **actual** lower counts satisfying
$$
             H_+=H+2,\qquad H\equiv z\bmod q,\qquad
             |H-T|\le17954\cdot 2^r3^{N-r}.                     \tag{1}
$$
They give $\gg 2^{k/4}/(q\sqrt k)$ distinct lower counts by exactly the same averaging and separation argument as for odd moduli. In particular a free length $O(\log(2q))$ suffices with absolute constants. The dyadic part needs one fixed finite intervention *inside* the middle for the proof of the lower bound.

Write $B$ for the appropriate balance and $h=105,365$ for the ordinary prefix height. With **arbitrary** fixed exterior, the distribution statement before that intervention is
$$
 \Pr[H\equiv z\bmod q\mid B=0]=
 \frac gq\Pr[H\equiv z\bmod g\mid B=0]+O(2^{-ck}),\qquad
                    g=\gcd(q,4h).                              \tag{2}
$$
Here the input middle is uniform. The required local occupancy at $g$ will use the specific address tail of (1). We make no general assertion of uniformity modulo four.

## The Fourier task

As in [the odd proof](chan-pak-odd-conductor.md#fourier-reduction), $H=hK+P_{\le3}$ where $K$ is the Hamilton path count on the chain with both apices and no prefix block. For a primitive character at conductor $a\mid q$, put $d=a/\gcd(a,h)$. Whenever $d\nmid4$ we prove exponential cancellation for $K$ at primitive conductor $d$ with an arbitrary real polynomial twist of degree at most three. This absorbs the prefix correction, the arbitrary exterior, and the exact balance test. The remaining characters are precisely those of conductor dividing $g$. Fourier inversion, absorbing the $O(\sqrt k)$ conditioning cost and shrinking the exponent, gives (2).

Use the [four-contact argument](chan-pak-two-apex-four-contact-lift.md) and [its single-reading version](chan-pak-odd-conductor.md#large-odd-conductors-for-the-single-reading). For emphasis we state what is needed when $d$ is even. Vary four disjoint classes of sites in just one row each. After three Cauchy–Schwarz differences, only coefficients with one variable from each of the four classes matter in the final linear test. Site differences in each of the first three classes are denoted by $\Delta$. For a test interval with every selected non-test site at least two steps away, apply
$$
                    Q(S)=(2S-1)(2S-3)(3S-2)
$$
in the forward site shift. The resulting coefficients modulo **any** $d$ have the form $v,2v,4v,\ldots$ starting at the first tested site. Indeed the integer recurrence $(S-2)Q(S)$ annihilates the original sequence by the available-part count, without division in the coefficient ring.

For $L=\lceil\log_2 d\rceil+2$ filtered positions there are at most $O(d^{o_{\epsilon\to0}(1)})$ amplitudes $v\bmod d$ of energy $\sum_{i=0}^{L-1}\|2^iv/d\|^2\le\epsilon L$. Take centered representatives $y_i$ and record $2y_i-y_{i+1}=t_i d$. Each nonzero carry needs one normalized distance at least $1/3$, so at most $18\epsilon L$ carries are nonzero. Given the carries, initial representatives differ by at most $d/2^{L-1}$ by iteration. The binomial count of carry patterns proves the assertion, even for even $d$. Outside that list a test of length $L+3$ costs $d^{-\Omega(1)}$ in absolute mean, by the independent bit product bound and the fixed squared-energy cost of $Q$.

## Projecting onto a large odd part

For large $d$ write $d=2^b m$ with $m$ odd. If $m\ge\sqrt d$, repeat the single-reading proof modulo $m$ with the longer tests just described. Its local amplitude difference remains valid after projection to $m$ since 2 is invertible there. Small energy is assessed **at the full denominator**. More precisely, if both test amplitudes are on the small list modulo $d$, project that list modulo $m$, multiply by the respective inverse powers of two to move the two origins to the same index, and subtract the two lists. The resulting set still has size at most $O(d^{o_{\epsilon\to0}(1)})$. The local difference has maximum atom $m^{-\Omega(1)}$ under the good preceding events from the odd proof. All three probability costs are $d^{-\Omega(1)}$ since $m\ge\sqrt d$. This avoids any loss proportional to the size of the even part.

## Projecting onto a large dyadic part

Now $b\ge(\log_2 d)/2$. We need a different arrangement. A useful four-site identity is the following. For four increasing positions with successive gaps $a,s,c$ all at least two, the quartic coefficient in $K$ is

| row pattern up to interchanging the rows | coefficient |
|---|---:|
| $xxyy$ | $2^{a+c-2}$ |
| $xyyx$ | $2^{a+c-1}(3^{s-1}+1)$ |
| $xyxy$ | $2^{a+c-1}3^{s-1}$ |

The first two follow from [the separated and nested coefficients](chan-pak-two-apex-four-contact-lift.md#1-the-coefficient-at-four-contacts). In the last case, each apex's earlier marked site must be its outgoing contact. Reversing either assignment would leave an interior gap with no available slot. Both apex orders are allowed and the three gaps have respectively two, three and two choices per unmarked site. The two incoming signs multiply to one. In particular if either outside gap is at least $b+2$, the coefficient vanishes modulo $2^b$.

Lay out alternating clusters
$$
                (X_1\,Y_1)\quad (X_2\,T)\quad
                (X_1\,Y_1)\quad (X_2\,T)\quad\cdots
$$
with at least $b+3$ unused sites between clusters. $X$ blocks vary first-row bits, $Y_1,T$ second-row bits. Within a cluster the first block ends two positions before the second starts. Use length $l=\lfloor b/10\rfloor$ for each block except $T$, whose length is $L+3$. Difference the first three types, leaving all $T$ as tests. There are $\gg k/\log d$ copies.

For a test in an $(X_2,T)$ cluster only its local $X_2$ and a single common $(X_1,Y_1)$ cluster survive modulo $2^b$. Otherwise one of the two outside gaps crosses clusters. In both possible orders the pattern is $xyxy$. In the notation $i\in X_1$, $u\in Y_1$, $j\in X_2$, $t\in T$, an earlier $(X_1,Y_1)$ supplies
$$
             2^{u-i+t-j-1}3^{j-u-1}
$$
to the coefficient before differencing. A later cluster supplies $2^{t-j+u-i-1}3^{i-t-1}$. The later term has ratio $2/3$ as $t$ varies and is killed by the filter. For the earlier term the multiplier is $Q(2)=12$. Thus at the first site $t_0$ of a test its filtered amplitude, up to the primitive unit, is
$$
  12\left(\sum_{\text{earlier clusters }D} A_D\right)
       \sum_{j\in X_2^{\rm local}}\Delta_j\,2^{t_0-j-1}3^j,\qquad
  A_D=\sum_{i\in X_1^D,\,u\in Y_1^D}
          \Delta_i\Delta_u\,2^{u-i}3^{-u-1}                     \tag{3}
$$
modulo $2^b$ only. The residue 3 is a unit in this projection.

Pair successive tests disjointly. Their cumulative sums differ by the one intervening $A_D$. Factoring $A_D$ at the inner ends of its two blocks gives a unit times four times the product of two signed binary sums, each with powers $0,\ldots,l-1$ and odd weights. Unless all differences vanish in one block, the valuation of either sum is the first nonzero position and is at most $l-1$. Thus with probability at least $1-2^{1-l}$ one of the two cumulative sums has valuation at most $2l$. These sufficient events are independent across pairs. Given the $X_1,Y_1$ inputs select such a test. Its remaining sum in (3) uses powers $1,\ldots,l$ of two with odd weights. After multiplication by the chosen prefactor the valuation at the first differing bit of two settings of $X_2$ is at most $2l+2+l<b$. For a fixed second copy every setting is distinct modulo $2^b$, giving maximum atom $2^{-l}$. The projected small-energy list has subpower size so membership costs $d^{-\Omega(1)}$. These local necessary events are independent across chosen tests conditional on the first two classes. The unprojected coefficients may be dependent. This argument uses only independence of the projected tests.

Combining the two large-part arguments, the absolute test mean costs $d^{-\Omega(1)}$ per group after successive averaging. Multiplying over groups and taking the eighth root proves exponential decay for all sufficiently large $d$.


## Bounded conductors and a four-site tensor

For any remaining $d$ with an odd prime factor use the [small-conductor paired-site argument](chan-pak-odd-conductor.md#a-local-test-for-bounded-conductors) at that prime. Its detection test only requires a coefficient which is nonzero after projection. For $d$ a power of two at least 8 we use this finite identity.

Take disjoint groups of four consecutive positions with starts spaced by 16 sites. Vary $x,x,y,y$ respectively on the four positions, using independent bits across all sites. Let $i,j,k,l$ be group indices for the bit of each of the four types in order, with no requirement that the indices be sorted or distinct. The quartic coefficient modulo eight is
$$
      4\big([i=j][k=l]+[i=l][j=k]+[i=j=k=l]\big).               \tag{4}
$$
**Finite proof.** Start with the empty-prefix state for $K$. The zero-letter transition $Z$ satisfies $Z^{13}=Z^5$ modulo eight by the certificate below. Between selected sites in distinct groups there are at least twelve intermediate sites. Their counts change by multiples of sixteen when the ordered distinct group labels are compressed to consecutive labels. The initial and final zero runs are irrelevant since the four tests all lie inside the selected span, so every earlier and later position has a forced slot. Hence it suffices to test the 75 weak orders on four labels. At each selected site use the signed transition $M_j-Z$ for the appropriate letter $j=2,1$, and zero letters elsewhere. The checker verifies (4) in every case.

After differencing the first three bit types let $u_i,v_i,w_i$ be their differences modulo two. These are independent fair bits. For the test at group $l$ the numerator modulo eight is four times
$$
    A w_l + B u_l + u_l v_l w_l \pmod 2,\qquad
          A=\sum_i u_i v_i,\quad B=\sum_i v_i w_i .
$$
For each fixed hypothetical pair of parities $A,B$, the expression is one with probability at least $1/8$ independently in each group by the nonzero cubic term. Sum the product bound over the four choices of parities, ignoring the respective parity restrictions after fixing them. A nonzero coefficient modulo eight costs at most $\cos(\pi/d)$ on the actual test at modulus $d$. This proves the required exponential decay on the finite remaining range of conductors, and completes (2).

## Occupying the low residue inside the same middle

The residual problem is bounded. Here is a uniform two-letter control with repetition. Set $(h,L)=(105,12)$ or $(365,36)$ respectively. Put
$$
 \mathcal P=\{00,01,02,10,11,20,22\},\qquad
 W_p=(0^L p\,0^{L-2})^h .
$$
The patterns have zero area and zero diagonal statistic and are insulated by zeros. All $W_p$ have the same constant length $D=2Lh$, respectively 2520 or 26280. These constants suffice and are not claimed optimal.

The following finite facts use the 24-state matrices of the [area switch](chan-pak-eight-vertex-area.md#why-one-edge-of-the-walk-survives).
* All seven matrices $M_{W_p}$ equal $Z^L$ modulo $h$, and equal $Z^L M_p Z^{L-2}$ modulo four. The checker takes the indicated matrix powers modulo $4h$ on all basis rows.
* For either initial lower prefix row followed by **any** earlier word and any later tail over $0,1$ ending in zero, the seven insertions yield both odd residues modulo four. For this certificate close the union of the two initial rows under all letters modulo four. Close the acceptance column, first acted on by a final zero, under the two tail letters backwards. These give 65536 rows and 33 columns. Since $Z^6=Z^2\bmod4$, the two adjacent zero runs can be replaced by lengths four and two respectively, leaving 4096 rows and 8 columns. Check all seven patterns on every pair for the two required readings.

Now take middles $w=w' W_p$ with $|w'|=k-D$. The guard after the middle and the address form an eligible tail. When $B(w')=0$ the full middle is balanced. For any fixed pattern $p$ the [odd theorem](chan-pak-odd-conductor.md) modulo $\gcd(q,h)$ provides $\gg4^{k-D}/\sqrt{k-D}$ choices of $w'$ hitting the desired odd-part residue, since $h$ is bounded. All patterns keep this residue, and one can choose a pattern for each $w'$ to satisfy the required residue modulo $\gcd(q,4)$. The resulting words are distinct since $w'$ is unchanged. Thus the conditional probability at $g$ in (2) is bounded below by a positive absolute constant, using the upper bound $O(4^k/\sqrt k)$ on the total number of balanced words. For area the upper bound follows from [the exact formula](chan-pak-eight-vertex-area.md). For diagonal it is the local-interaction bound in [the two-scale alternative](chan-pak-terminal-scale-dichotomy.md#the-exact-binary-expansion), or the same disjoint-pair averaging proof applied directly to $J$.

The fixed repetition is only used to certify this positive lower probability at $g$. Apply (2) on **the entire free middle**, not conditioned on containing such a repetition. Shrink $\delta<c$ to absorb the error relative to $1/q$ and obtain (1). The threshold can be very large. The logarithmic length is an existence bound and does not give an efficient way of finding every desired word.

**FINITE-EXACT checks.** Run `python3 -B 04-computation/experiments/chan_pak_all_conductors.py`. The [checker](../04-computation/experiments/chan_pak_all_conductors.py) verifies the weak-order tensor, the two zero-transition periods, the row and column closures and the repeated control matrices.

**OPEN.** Exponential modulus in available length and exponential height uncertainty need comparison with their constants. The present modulus exponent is still much smaller than required to force quotient zero.

## Why uniformity cannot force the last quotient

**PROVED.** Even a large improvement to (2) has a limit. Suppose an arbitrary probability law on integers $H$ is supported in $|H-T|\le W$, with $W\ge1$. If for every odd $3\le q\le Q$ and every residue $z$ one has
$$
             |q\Pr(H\equiv z\bmod q)-1|\le e^{-ak}
$$
for fixed $a>0$, then for sufficiently large $k$
$$
                   Q=O_a\big(W/k+\sqrt W\big).                   \tag{5}
$$
The same conclusion holds if only the primitive biases $|\mathbb E e(H/q)|$ have this upper bound. The displayed relative uniformity implies that bias bound by subtracting the uniform law.

Take $n=1+\lceil16\pi e W/Q\rceil$ where $e$ here is the base of natural logarithms. If $Q<8n$ we already have $Q=O(\sqrt W)$. Otherwise choose $n$ odd integers $q_i$ in $[Q/2,Q]$, in increasing order and spaced by at least $Q/(4n)$, using indices $0\le i<n$. For instance start at the least odd integer at least $Q/2$ and take step $2\lfloor Q/(4n)\rfloor$. Put $t_i=W/q_i$ and
$$
          f(t)=\mathbb E\cos(2\pi t(H-T)/W).
$$
Then $f(0)=1$, $|f^{(n)}|\le(2\pi)^n$ and $|f(t_i)|\le e^{-ak}$. Interpolate at the $n$ nodes and evaluate at zero. The remainder is at most $(4\pi W/Q)^n/n!\le4^{-n}$. The Lagrange weights satisfy
$$
 |L_i(0)|=\prod_{j\ne i}\frac{q_i}{|q_j-q_i|}
      \le\frac{(4n)^{n-1}}{i!(n-1-i)!},\qquad
 \sum_i |L_i(0)|\le (16e)^{n-1}.
$$
Thus $1-4^{-n}\le(16e)^{n-1}e^{-ak}$, giving (5). In fact uniform relative error $o(1)$ for every such modulus already requires $Q=o(W)$ as $W\to\infty$, since otherwise $n$ stays bounded along a subsequence.

There is a second obstruction even to mere support for the guards used in (1). Put $R=2^r3^{N-r}$, $M=C3^N D_r$ with $D_r$ the right-hand ternary address, and let $B_0$ be the initial inactive mass, 5058 or 8270 respectively. For the active slots the tested slot before apex $b$ either passes inside the final $r$ sites or misses that entire tail. If it passes, the other end test can fail only when its slot misses **both** the tail and the preceding zero. For the inactive slots a required start is impossible in the first $r+1$ zeros. Thus the full set of lower counts lies in
$$
         M-\tfrac23 CR\ \le H\le\ M+(C+\tfrac23 B_0)R .
$$
This interval has diameter $(5C+2B_0)R/3$ strictly smaller than the error bound $W=(2C+B_0)R$ of the respective construction. Its odd integers number at most half its diameter plus one, strictly less than $W/2$. Therefore for odd $q>W/2$ at least one residue is absent. Yet for odd $T$, **just** $H\equiv T\bmod q$ with odd $q>W/2$ and $|H-T|\le W$ would suffice since $H-T$ is a multiple of $2q$. The open problem asks for that particular residue in its own window. Neither obstruction excludes such an aligned choice.
