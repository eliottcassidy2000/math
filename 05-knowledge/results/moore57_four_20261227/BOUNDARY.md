# A second primitive circle at the 32 boundary

**PROVED.** The exchange of a repeated part for distinct neighbours has an exact continuation back to a second pair of primitive gains. For $r=2^k$, $k\ge1$, put $q=r^2+1$. Rotate the pair $(r-1,r+1)$ into the [eighth wedge](WEDGE.md#two-eighth-wedges-and-their-matching). It becomes $(r,1)$ of norm $q$. Ask for a second point with first coordinate **exactly one smaller**. Its second coordinate has to satisfy
$$
 (r-1)^2+t^2=r^2+1,\qquad t^2=2r .
$$
Thus it exists precisely for odd $k$, and $t=2^{(k+1)/2}$. It is primitive since $r-1$ is odd. For $k=1$ it is the same orbit by coordinate interchange. For odd $k\ge3$ it is in the strict wedge, giving the different primitive gain pair
$$
 (r-1-t,\ r-1+t).
$$
The two pairs have equal squared norm $2q$ but their sums differ by two. Both are realizable as gains of marked tournament matrices by the [one-pair construction](WEDGE.md). For even $k$ this unit change of first coordinate fails, without excluding larger changes.

At $k=5$ the leg $t=8$ is the square root of the new edge sum. We obtain
$$
 (31,33)\longleftrightarrow(32,1),\qquad
 (23,39)\longleftrightarrow(31,8),\qquad
 1025=32^2+1=31^2+8^2=5^2\cdot41.
$$
These exhaust the primitive wedge at that norm since $2^{\omega(1025)-1}=2$. The further point $(25,20)$ is imprimitive. On the gain side, $(31,33)$ has square sum 64 while $(23,39)$ has sum 62. Equal norm preserves the circle and can lose the edge.

More generally this gives a constructive obstruction to primality of $2^{2k}+1$ whenever $k$ is odd and greater than one. The familiar factor 5 follows by reduction. The geometry actually gives the second primitive orbit, which mere divisibility does not exhibit. On the other hand the [single-orbit test](WEDGE.md#two-eighth-wedges-and-their-matching) still needs a uniform exclusion at untested Fermat indices. The $k=1$ observation $2r+1=5$ is also the sole solution of $r^2+1=2r+1$ for positive $r$. These two parameters must be distinguished subsequently.

## Where the integer fruit score goes

The [incoming square exchange](../../../research/torus-square-exchange.md) identifies the requested reciprocal geometry. Normalize the dyadic parts to barycentric mass $\ell$. The three reciprocal heights have common product $\ell_i(1/\ell_i)=1$. The unique integral shape is a permutation of $(1/2,1/4,1/4)$ and has score $N=2$. In the earlier [direct-side theorem](../moore57_nonlinear_20261227/FRUIT.md) the lengths of this subdivision lie on the degenerate boundary. The reciprocals are strictly triangular.

For the two gain pairs $a=s-d,b=s+d$, adjoining the third part $2s$ gives
$$
 F=2+\frac{4d^2}{s^2-d^2},\qquad \text{reciprocal triangle}\iff d/s<\sqrt5-2.
$$
The bound is the [regular dodecahedral slope](../moore57_nonlinear_20261227/TILINGS.md#the-interior-is-dodecahedral). For the second primitive point, $d/s=\sqrt{2r}/(r-1)$ decreases strictly for $r>1$. At $r=32$ we have $8/31>\sqrt5-2$, so the second point crosses **outside** the triangle, whereas $1/32$ is inside. The exchanged triple $(31,33,64)$ has score $2+4/1023$. The next admissible odd exponent gives $16/127<\sqrt5-2$. Thus the two orbits of the unit-change construction first both satisfy the reciprocal triangle at $r=128$. The second triple has perimeter $4(r-1)$, so the dyadic assumption does not follow it.

## The ternary ladder and the Hamiltonian readings

For the [ladder](../../../research/collatz-7-21-63-square-sum-zsigmondy-chan-pak-ladder.md) let $a_j=(7\cdot3^j-1)/2,\ b_j=a_j+1$. Its sum $7\cdot3^j$ first reaches an attainable tournament path count at 63, following the omissions 7 and 21. The previous [microcosm](../microcosm_squaresum32_metagraph_selector_20261116/MICROCOSM.md) reads these as the two singleton separators among the first 32 odd integers, at positions 4 and 11. The inverse map to addresses is $(h-5)/2$, giving 1 and 8. The forward map is $2n+5$.

The [square exchange calculation](../../../research/torus-square-exchange.md#the-unique-square-boundary-on-the-ternary-ladder) proves that $2b_j$ is square only at $j=2$. In the nontrivial coprime split of $s^2-1=7\cdot3^j$, the factors are $7,3^j$ in some order, so $3^j$ is 5 or 9 and only 9 works. At this rung $a_2=31,\ b_2=32$. It is the unique meeting with the unit-change construction above. The first square-sum cycle at 32 already exists before the new edge of sum 64 can occur. That edge needs 33. See [THM-4851, square-sum prehistory](../../../01-canon/theorems/THM-4851-the-prehistory-of-the-square-sum-numbers-unique-cycles-at-32-and-33-terminal-spectrum-with-the-hole-at-39.md).

The phrase “5 only” needs a specified comparison pair. Among 5 and the next odd count 7 only 5 occurs. It would be false for the whole spectrum of tournaments on five vertices. The [finite control](check_boundary.out) counts Hamiltonian paths over every one of the 1,024 labelled tournaments at this order and gives seven different counts. It separately checks the primitive circle and the first crossing. Run `python3 -B check_boundary.py`.

## The tournament parity input to the interval test

The normalized unlabelled tournament count $U_{2j}=T(2j)/2^j$ has the supplied parity by the [even-order Burnside calculation](../../../research/torus-square-exchange.md). Combining it with [the primitive circle count](WEDGE.md), for $j\ge2$ put $w(j)=(U_{2j}+C(j))\bmod2$ in $\{0,1\}$. The two summands detect complementary prime-power types. In an open square interval only odd powers can occur, so the exact prime count is also
$$
 \sum_{n^2<j<(n+1)^2}\ \sum_{\substack{e\ {\rm odd}\\j=z^e,\ z\ge2}}\mu(e)\,w(z).
$$
For a prime power the inner sum is the divisor sum of the Möbius function on the exponent. For an integer with two distinct prime factors every root still has both, so every term vanishes. At $n=1$, $2,3$ are correctly counted. Compare the [split determinant test](../../../research/torus-circle-burnside.md) on the same intervals, which directly recognizes primes via a different mask. Uniform positivity of the displayed sum remains open.
