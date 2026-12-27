# One vertex, the determinant-one square root and the extra digit at 63

**PROVED.** The plane map of [the vortex argument](VORTEX.md) has a rational determinant-one square root which implements an actual one-vertex tournament extension on a specified infinite family. At 71 its action on Moore contrasts is the twelfth Fibonacci step. At 63 the two coordinates remember **six** different Fermat indices where the visible height remembers only two. This distinguishes precisely the first five doublings requested, and also admits a sixth. No primality criterion is inferred.

## One step instead of two

Write
$$
 T=\frac1{20}\begin{pmatrix}25&-225\\-1&25\end{pmatrix},\qquad
 \ell(a,b)=a-15b .
$$
Direct multiplication gives $\det T=1$, $T^2=S$ for the matrix in [the lift](VORTEX.md), and $\ell T=2\ell$. The opposite functional $a+15b$ has multiplier $1/2$. The two functionals need not be independent after reduction. This is the essential distinction at 63. Denominators are units at both 63 and 71.

Modulo three the actions of $T,T^2,T^{-2}$ are respectively
$$
 (-a,a-b),\qquad (a,b+a),\qquad (a,b-a).
$$
For balanced first digit $a$ the register $\ell$ reduces to $a+3b\bmod9$. On that component $T^{-2}$ gives multiplication by seven. On the full 63-component it gives multiplication by $1/4$, which is 16, **not** seven. Multiplication by seven would lose an entire coordinate modulo seven. This agrees with the [independent six-bit preparation](../../../research/torus-63-lift.md#exactly-what-the-shears-measure).

For $K=2X+I$ with $K^2=225I$ on leaf contrasts, $T$ preserves $(Kf,f)$. Its lower action is
$$
 B=(25I-K)/20=(12I-X)/10.
$$
It has multipliers $1/2,2$ at $7,-8$. At 71 the [Fibonacci operator](WHEEL.md#the-degree-two-and-degree-57-coordinates) $Y$ has corresponding eigenvalues $9,-8$, whose twelfth powers are $36,2$. Thus $B=Y^{12}$. On the real free space $B=2I-3Q/2$. The same operation gives a contraction on the positive eigenspace and expansion on the negative one. This is why iterating the determinant-one map alone cannot select the unknown projection.

## The signed triple as a lifted orbit

On a positive odd height $H$ mark the plane by $\ell=1-H$. The two signed children act by
$$
 H\longmapsto 2H-1:\quad v\longmapsto Tv,\qquad
 H\longmapsto 2H+1:\quad v\longmapsto Tv-2e_1 .
$$
Indeed their new marks are $2\ell$ and $2\ell-2$. The first action is **literal** on the transitive-module family in [the deletion proof](RESISTANCE.md) at every $H_k=2^k+1$, $k\ge7$. Lengthening the module by one realizes $H_{k+1}=2H_k-1$. The upper child is also a one-vertex extension of that same parent. It need not continue in the same family. Thus we can mark this chain by $v_k=T^k(-1,0)^t$ with $\ell(v_k)=-2^k$.

The [old signed triple](../mod9_vortex_solfeggio_marked_carry_20261208/README.md) $(-1,5,-7)$ reads $(8,5,2)$ modulo nine. It cannot be an orbit under multiplication by four modulo 63 as written, since $-7$ vanishes at seven and the other two are units. Starting at $-1$ the unique corrected cycle is
$$
 -1\ \longmapsto\ -4=5-9\ \longmapsto\ -16=-7-9\
 \longmapsto\ -64\equiv-1\pmod{63}.
$$
These are exactly the even steps of the actual chain starting at any $k\ge7$ divisible by six. Its step of three binary doublings uses $2^3=3^2-1$, so it reverses the mark modulo nine. In signed accelerated Collatz the same difference $8-9=-1$ gives the two negative points $-5,-7$, with the **plus** numerator convention. The orbit of tournament marks and the orbit of signed integers have different transition rules.

The projected mark returns after six binary doublings. But
$$
 T^6=S^3=\begin{pmatrix}1&0\\21&1\end{pmatrix}\pmod{63}.
$$
For any mark with $3\nmid a$, this keeps $\ell$ unchanged and changes $b$ by an element of order three. Since $2$ has order six at 63, all $v_k$ have period exactly 18. This is a concrete use of the longer ternary strip in the [two Smith factors](VORTEX.md#where-63-keeps-a-third-digit).

### Fermat indices

Take $k=2^j$ for $j\ge1$. The exponents have period six modulo 18, since division by two reduces the comparison to powers of two modulo nine. The heights modulo 63 have period two, while the marked states see all six steps.

| $k$ | $H_k\bmod63$ | $v_k\bmod63$ |
|---:|---:|---:|
|2|5|$(53,8)$|
|4|17|$(53,34)$|
|8|5|$(53,50)$|
|16|17|$(53,55)$|
|32|5|$(53,29)$|
|64|17|$(53,13)$|

Thus $\{2,4,8\}\subset\{2,4,8,16,32\}$ traces three and then five states. The return is after six. The indices here start with the **second** Fermat number, since the first exponent is 1. The fifth row already has composite height $2^{32}+1=641\cdot6700417$. At every prime height of this form $H_k=1^2+(2^{k/2})^2$, so the triangular half-step of [the Christmas calculation](RESISTANCE.md#which-contraction) applies with a specified pair of squares. The representation itself also holds in the composite case.

## A sharp 29 to 30 boundary for the two digit readings

**FINITE-EXACT.** Set $M=63\cdot71=4473$. Use $m$ steps of the signed height map starting from any fixed marked state modulo $M$. Call the upper choice a 1 and the lower choice a 0. Let the word represent $w=\sum_{i=0}^{m-1}d_i2^i$, first decision most significant, retaining leading zeros. Relative to the all-lower continuation, the displacement is
$$
 v=-2\sum_{i=0}^{m-1}d_i T^i e_1,\qquad
 (a-15b,a+15b)=(-2w,-2^{2-m}\operatorname{rev}_m w)\pmod M .
$$
This follows from the two left eigenfunctionals. The second reading reverses the $m$ bits. The map from the plane to these two readings has kernel $(0,jM/3)$, $0\le j<3$, since $30b=0\bmod M$ and $15b$ then vanishes. Its image is precisely pairs equal modulo three. Distinguish the signed, scaled readings here from the unscaled integers $w,\operatorname{rev}_m w$.

| Bits | Plane displacements attained | Pairs of readings attained |
|---:|---:|---:|
| 28 | 19,997,663 | 6,669,239 |
| 29 | 20,007,681 | 6,669,243 |
| 30 | 20,007,729 | 6,669,243 |

All compatible reading pairs occur with **29** bits, but 48 displacements are missing. For example $(1088,1602)$ occurs at $w=325386437$ while $(1088,111)$ and $(1088,3093)$ are absent, with exactly the same two readings. At 30 bits $(1088,111)$ occurs at $w=634488629$. All displacements occur, and the sets are nested by padding on the left. Separately the first full-plane widths are 19 for modulus 63 and 16 for modulus 71. Combining them requires the *same* binary word.

The [finite computation](plane.cpp) starts with $\{0\}$ and unions each set with its translate by $-2T^i e_1$. Rows of bits implement cyclic shifts in the first coordinate. The second reading count identifies the three translated rows of the kernel at 63 and 4473. [Output](plane.out) gives modulus, width, full count and projected count, then explicitly lists the 48 holes. The [independent split search](check_doubling.py) meets the low and high bits in the middle for the specified witnesses and absences. [Witnesses](check_doubling.out) use the chronological convention above.

## Passing to actual terminal tournaments

There are two different scopes. The computation holds for **numerical** signed children. From a fixed height above 21 none of the deleted addresses is encountered. It does not produce one-vertex extensions for an arbitrary word.

Nevertheless every plane displacement has terminal realizations with any prescribed initial height **modulo $M$**. Indeed take a realizing word $w$ at width 30 and an odd representative $H_0>21$. Its endpoint is
$$
                       L=2^{30}(H_0-1)+2w+1 .
$$
Apply the [synchronized returns theorem](../../../research/torus-synchronized-returns.md) with target $L$, prime 71 and exponents $(31,2,1)$. It gives actual heights $L'$ congruent to $L$ modulo $2^{31}M$. Arbitrarily large such heights follow by increasing the ternary exponent, using the stated lower bound on the number of distinct heights. The numerical ancestor $1+(L'-1-2w)/2^{30}$ differs from $H_0$ by a multiple of $2M$, so it is odd and has the required residue. The extra binary digit in the congruence is what fixes this parity. The same word acts from the same initial modular mark. This realizes a terminal height with both signed successors and their sevenfold counts by that theorem. Realizability of every intervening ancestor as an induced subtournament is a separate open requirement.

### Reproduction

Run the following here with a C++17 compiler and Python 3.10 or later.

```sh
tmpdir=$(mktemp -d)
c++ -std=c++17 -O3 plane.cpp -o "$tmpdir/plane"
"$tmpdir/plane" | diff -u plane.out -
python3 -B check_doubling.py | diff -u check_doubling.out -
```
