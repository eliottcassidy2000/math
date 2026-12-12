# Exponential dependence between the two raw plane tests survives double interlacing

Choose three independent uniform raw denominator-nine heaps and choose the fourth to make their XOR zero at width $h$. Write $F(x)=Q_h((x-2)/9)$ and $A(x)=3x+8\bmod2^h$. Let $B$ be the event that the four $A(x)$ XOR to zero, and $D$ the event that the four $F(x)$ XOR to zero. The $A(x)$ are exactly the raw denominator-27 addresses for the same four outputs. Let $I$ require three nondegenerate interlaced planes, one in each of the raw-nine, raw-27 and output coordinates. Thus $I$ implies $B\cap D$.

**PROVED.** For the largest real root $\rho=5.6749989482\ldots$ of
$$
                     \rho^3-3\rho^2-18\rho+16=0 ,
$$
one has $\Pr(B)=\Theta((\rho/8)^h)$. At every $h\ge6$ one has $\Pr(I)\ge(3/512)2^{-h}$. The uniform Collatz affine bound gives $\Pr(D)\ll2^{-0.57158748885h}$. Consequently
$$
  \frac{\Pr(I)}{\Pr(B)\Pr(D)}\gg 2^{0.06696h}.
$$
In particular even after retaining only the genuinely interlaced successes in the numerator, the joint probability eventually exceeds the product of the *unrestricted* marginals by an exponential factor. This identifies a shared source of wins. The sign of the unrestricted difference depends on the two exclusive classes. [Finite census of exclusive wins](AFFINE-FIRST-FAILURE.md) · [All-width affine probability bound](SLOPE-TRANSFER.md) · [Cubic conjugacy](CUBIC-CLOCKS.md)

## How the cubic eigenvalue arises

Start with pure tripling. At each position the four raw bits $e=(e_i)$ have even parity and all eight choices are equally likely. For current carry tuple $c$, the four emitted bits are $(3e_i+c_i)\bmod2$. They have even parity just when $\sum c_i$ is even. The new carries are $\lfloor(3e_i+c_i)/2\rfloor$. Sorting loses no information for this event since all even raw patterns have equal weight. With initial carries zero the seven reachable live sorted states group into three classes
$$
 \{0000,2222,0022\},\qquad
 \{0011,1122,0112\},\qquad
 \{1111\}.
$$
Allow transitions into a new live state only. Counting the eight raw patterns at each representative gives the same totals inside each class and the matrix
$$
                        M=\begin{pmatrix}1&6&1\\2&2&0\\8&0&0\end{pmatrix}.
$$
For $h\ge1$ the number of ordered raw triples surviving pure tripling is $8e_1^t M^{h-1}\mathbf1$: the last raw bits may be chosen freely once the incoming carries pass. The characteristic polynomial is the cubic in the theorem. The matrix is primitive since it is irreducible with a self-loop. Its Perron root thus gives survival $\Theta((\rho/8)^h)$.

The same two-sided estimate holds after adding any **fixed** integer offset to tripling. Indeed the fourth Walsh energy is invariant under inversion of a permutation. Postcomposing with an integer shift becomes precomposing its inverse with the opposite shift. On each column of the Walsh matrix the [odometer inequality](ODOMETER-TENSOR.md) bounds the resulting fourth norm by a width-independent multiple in both directions. For offset 8 the factor in the fourth-power sum is at most $3^4=81$ in either direction. Dividing the energy by $2^h$ gives the probability on the raw XOR plane.

**Exact finite recurrence for offset eight.** With initial tuple $8888$, the same sorted transition, including dead states with zero outgoing edges, has 31 reachable states. If $n_h=8^h\Pr(B)$, $n_0=1$, its generating function is
$$
 \sum_{h\ge0} n_h t^h =
 \frac{1+t+5t^2-69t^3+82t^4+68t^5-3928t^6-7680t^7+5376t^8+15360t^9-21504t^{10}}
 {(1-2t)^2(1-t^2)(1-3t-18t^2+16t^3)} .
$$
One finite certificate is to multiply the denominator by the exact initial sequence obtained by this 31-state recurrence. Check all coefficients through degree 41. Beyond the numerator's degree, every coefficient of the product is a fixed linear combination of entries of a power of the same 31-by-31 integer matrix. Vanishing in 31 consecutive degrees 11 through 41 therefore implies vanishing at every higher degree by Cayley–Hamilton. The [integer replay](cubic_raw_overlap.py) performs precisely that certificate. Although this polynomial and the critical polynomial are both cubics, the former comes from the three live carry classes.

## A cylinder of actual planes with interlacing in all three coordinates

Fix the four low six-bit raw addresses $20,24,55,59$. Attach the same high tail to the first pair, an independently chosen common high tail to the second pair. On a low prefix $x$ compute the rational arithmetic endpoint by starting the numerator $v=x-2$ over denominator nine and applying $v\mapsto v/2$ on even steps and $v\mapsto(3v+9)/2$ on odd steps. If $g$ odd bits are emitted, the unused high tail $z$ enters at $(3^gz+v_{\rm end})/9$. The respective data are:

| Low raw $x$ | $g$ | $v_{\rm end}$ | Low parity word $F_6(x)$ | Low $(3x+8)\bmod64$ | Carry above bit six |
|---:|---:|---:|---:|---:|---:|
|20|3|18|42|4|1|
|24|3|18|38|16|1|
|55|2|9|9|45|2|
|59|2|9|5|57|2|

The intra-pair differences are the fixed finite masks $12,12,20$ in the raw-nine, parity and raw-27 coordinates respectively. This holds for **every** pair of high tails because the upper maps within each pair are identical. In each of the three low quartets the other two directions have bits both below the highest bit of the fixed mask and above it. Their high parts remain equal to one another under every extension. Consequently no bit cut can place any two of the directions on opposite sides. All $4^{h-6}$ unordered lifts are distinct, and their 24 orders give the probability in the theorem. The example uses no top-bit rectangle or repeated heap.

For fixed $6\le r\le h$ one can sum many such certified templates. Mark one short direction and two distinct low edges of that direction at width $r$. Require exact agreement of the parity arithmetic states and of the tripling carries *within* each edge, equal intra-edge masks across the two edges in all three coordinates, and the same strict low-bit interlacing check. If $K_r$ is the number of unordered two-edge templates, independent unequal high tails on the two edges give
$$
                2^h\Pr(I)\ge \frac{24K_r}{4^r}(1-2^{r-h}).
$$
There is no duplicate: only the marked direction has zero high raw difference when the two raw tails are unequal. At $r=6,8,10,12,14$ the values of $K_r$ are respectively $4,196,5360,108318,1913882$. The last gives $\liminf 2^h\Pr(I)\ge0.1711143851$. The single displayed seed permits equal tails as well. This gives a positive lower bound on the common mass and leaves growth in $h$ of the entire common interlaced mass open.


## Both exclusive outcomes also contain an all-width interlaced family

**PROVED.** At every $h\ge6$ there are at least $24\cdot4^{h-6}$ ordered successes exclusive to **each** denominator whose winning raw and output planes are double-interlaced. To build them, use the raw board for the winning denominator and attach independent common tails to its two edges as above. The table gives low words in edge order.

| Winning inverse scale | Winning raw words | Parity outputs | Losing raw words |
|---:|---|---|---|
| 9 | 4,8; 23,27 | 26,22; 41,37 | 20,32; 13,25 |
| 27 | 8,15; 18,21 | 46,51; 12,17 | 0,45; 46,47 |

For the first row the two edges have respective arithmetic states $(g,v)=(3,9),(3,18)$ over common denominator nine. For the second these are $(4,54),(2,9)$ over denominator 27, using $v\mapsto(3v+27)/2$ on an odd step. In both rows the raw and output intra-edge masks agree and the other directions already cross those masks strictly at six bits. The opposite inverse raw XOR is nonzero at the six-bit prefix and cannot be repaired by high bits. Thus both signs occur inside the unrestricted comparison on explicit growing families at every width, even with the interlacing conditions. A possible all-width advantage must compare their aggregate masses.

## A uniform upper bound on simultaneous survival

**PROVED with FINITE-EXACT ten-bit certificate.** For every affine section $F(x)=Q(ax+b)$ with $a$ odd, on a raw XOR-zero quartet the probability that *both* $F$ and $3x+8$ give zero XOR is $O(2^{-0.65481111 H})$, with a uniform constant in $a,b,H$. Conditional on raw tripling success the probability of parity success is therefore $O(2^{-0.1594312 H})$. The all-interlaced family above still forces a conditional lower bound of constant times $2^{-0.504621H}$. These estimates do not separate the leading unrestricted energies of the two sections.

The high maps after any fixed passing $h$-bit low quartet are, corner by corner, pairs $(Q(a3^{g_i}x+b_i),3x+k_i)$ where $g_i$ counts the low emitted odd steps and $k_i=\lfloor(3x_i+k)/2^h\rfloor$. For incoming $k=0,1,2,3$ the new carries stay in that set; an initial 8 enters it after one block of at least three bits. The mixed four-map probability is bounded by the geometric mean of the four individual probabilities. This follows exactly as in the ordinary plane inequality by expanding the two independent output XOR constraints against characters on the **product** of two binary spaces and then applying Hölder. The arithmetic mean bounds the geometric mean. Average over passing low quartets, distinguishing one of their four equally distributed corners. Thus a positive weight $v_{k,[a]}$, $[a]=a\bmod 2^{h-1}$, gives a sufficient certificate for a ten-step survival factor $q$ if at every state
$$
 \max_{a',b}\,\frac1{2^{3h}}\sum_{x} n_{a',b,k}(x)
  v_{\lfloor(3x+k)/2^h\rfloor,[a'3^{g(x)}]}
       \le q v_{k,[a]} .
$$
Here $a'$ runs over the lifts of $[a]$, $b$ over all residues modulo $2^h$, $n(x)$ counts successful pairs of the two remaining free low raw heaps when the first is $x$, and the parity weight $g(x)$ uses the actual lifted parameters. Iterating gives a constant times $q^{\lfloor H/h\rfloor}$ including the initial large-carry block and any remainder.

| Width | Worst unweighted joint numerator (denominator $2^{3h}$) | Certified factor $q$ with state weights | Exponent $-\log_2(q)/h$ |
|---:|---:|---:|---:|
|9|3,394,496|145170842081/6990713585664|0.621068456586|
|10|14,459,584|78315551807/7328682213376|0.654811117266|

The [block counter](joint_carry_block.cpp) evaluates squared joint derivative histograms. Basepoints differing by a direction or top-bit flip give identical buckets. Adding the top bit to the direction shifts both output masks by that bit. Endpoint degrees retain all multiplicities; each row is cross-checked against the raw total. All four top-bit lifts of $a,b$ are included when computing the emitted weights. The [positive-vector replay](joint_carry_bound.py) uses floating point to select weights and integer arithmetic for the displayed ratio. From this directory run:

```sh
c++ -O3 -std=c++17 joint_carry_block.cpp -o /tmp/joint-carry-block
/tmp/joint-carry-block 10 /tmp/joint-carry-ten.bin
python3 -B joint_carry_bound.py 10 /tmp/joint-carry-ten.bin
```

The same upper bound applies to any pair of prescribed output syndromes: for a repeated map into the product space the characteristic function of the syndrome is a sum of nonnegative fourth Walsh powers, so zero has maximal probability. For a fixed odd parity-output syndrome and zero affine syndrome the [conditional direction language](CUBIC-ONE-ERROR.md) yields a sharper, exponentially decreasing *normalized* mass.
