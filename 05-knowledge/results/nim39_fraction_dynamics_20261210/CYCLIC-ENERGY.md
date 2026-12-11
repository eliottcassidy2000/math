# How many cyclic additive parallelograms can become losing Nim positions?

For a permutation $F$ of the $2^h$ residues that preserves all low-bit congruences, write
$$
 b_F(d,s)=\Pr_x[F(x)\oplus F(x+d)=s],\qquad
 P(F)=\mathbb E_d\sum_s b_F(d,s)^2 .
$$
The additions are cyclic. This tests a uniformly sampled ordered cyclic parallelogram, including degeneracies, for output XOR zero. Use $\|b\|^2=\mathbb E_d\sum_s b(d,s)^2$. In the ordinary Collatz–Nim problem the input constraint itself is XOR zero. The cyclic test enters that problem when one averages the offsets of two arithmetic sections on a rectangle. [Application to the native slope](INTERLACED-PLANES.md)

**PROVED.** The sharp maximum over *all* binary tree permutations at every width $h\ge1$ is $(3/4)^{h-1}$. In fact, for $h\ge2$ let $F_0,F_1$ be the two child permutations obtained by deleting the first input and output bits. Then
$$
 P(F)=\frac38\big(P(F_0)+P(F_1)\big)
                -\frac14\|b_{F_0}-b_{F_1}\|^2 .
$$

Take an ordered raw quartet with $x_1+x_2=x_3+x_4$. Its eight possible low-bit patterns are equiprobable. In two patterns the first pair has equal parity and the last pair has the opposite parity. Removing the low bits leaves an odd additive carry between the two pairs. The four high outputs cannot XOR to zero even at their first bit, since the two child permutations each appear twice and each preserves or reverses parity. Two patterns use only one child, giving $P(F_0),P(F_1)$. In each of the other four, every side uses both children, with zero carry. Pair the two occurrences of each child. Their two cyclic steps agree up to sign, and $b_F(-d,s)=b_F(d,s)$ by exchange of endpoints. Their independent cyclic basepoints give exactly $\langle b_{F_0},b_{F_1}\rangle$. Averaging these eight values and completing the square proves the identity.

At width one every cyclic parallelogram has XOR zero. Iteration gives the bound, and the identity permutation attains it. Equality at width $h\ge2$ requires and suffices that both children attain equality and their entire derivative histograms coincide. For example one may use the identity on one branch and negation on the other. More generally cyclic translations and reflections of the input and XOR translations of the output preserve the histogram and can be chosen independently in the two branches. The squared defect records exactly what is lost each time a pair of children is joined.

## Exact native deficit and exponential decay

For $Q$, the even child is $Q(x)$ and the odd child is $Q(3x+2)$. Its second histogram is $b_Q(3d,s)$. If $C_h=2^{3h}P(Q_h)$ and $L_h$ is the ordinary sum of the squared differences of their integer histogram entries, the identity becomes $C_{h+1}=6C_h-2L_h$. The first strict loss is at width four. Here $C_4=1472$, against the unrestricted tree maximum $1728$ out of $4096$. Every odd affine change $Q_h(ax+b)$ has exactly this same cyclic energy at width $h$, because it permutes the cyclic parallelograms.

Furthermore $p_h=P(Q_h)$ obeys $p_{h+k}\le p_h p_k$. Indeed, conditional on the four low prefixes passing, the upper raw addresses are a uniform cyclic parallelogram with a common fixed additive carry on one vertex. Absorb this carry into that vertex's affine intercept. Each high output is an odd-affine input section of $Q_k$. For any four maps, the mixed cyclic parallelogram probability is bounded by the geometric mean of the four individual probabilities. To see this, expand both the cyclic constraint and the XOR constraint in the two groups' characters, then apply Hölder to the four Fourier columns, allowing complex conjugation. Each individual probability here equals $p_k$. The same proof applies to the restricted collision of any two such sections with common cyclic step. Thus $\lim p_h^{1/h}=\inf p_h^{1/h}$ exists; the zero-step contribution gives $p_h\ge2^{-h}$. Each exact fixed width gives a rigorous bound for the limit and for all sufficiently long tests, with a fixed prefactor. This concerns the cyclic experiment. The native XOR-input experiment has different asymptotics.

To reproduce the complete integer counts from this directory:

```sh
c++ -std=c++17 -O3 cyclic_nim.cpp -o /tmp/cyclic-nim
/tmp/cyclic-nim 16
```

The counter enumerates every cyclic derivative histogram, folding only reversal of a cyclic step, the top-bit symmetry of the step, and the common top-bit flip of the two basepoints. It checks the defect identity against the next direct count at each width. [Counter](cyclic_nim.cpp)

At width 16 the direct counts are $C_{16}=173837184256$ and $L_{16}=131379392128$. Thus $p_h\ll 2^{-\delta h}$ with $\delta=-(\log_2 p_{16})/16=0.6663158902\ldots$. Substituting this estimate for the mixed cyclic test in the [one-cut rectangle bound](INTERLACED-PLANES.md) lowers the input-side power from $0.381307\ldots$ to $0.3000631530\ldots$ for the native map and the specified fixed rational sections, with the same logarithmic factor. The output-side bound already used the exact identity-map probability.

## Independent counters and the 8 by 8 board

**PROVED.** For $k$ cyclic counters with sizes $2^{h_i}$, concatenate the blocks, least significant bit first within each block. Among all binary prefix-tree permutations of these addresses, the maximum probability of sending a uniform componentwise additive parallelogram to XOR zero is
$$
                        (3/4)^{\sum_i(h_i-1)} .
$$
Conditional on all four low blocks and success there, the remaining blocks are again a uniform product-group parallelogram, with four possibly different maps. The mixed Fourier bound applies on any pair of finite abelian groups. Taking the supremum on each block gives the upper bound by induction; the independent identity encodings attain it. For eight eight-bit row counters the exponent is **56**. If one *supplies* cyclic counters of widths $18,12,6,2,1$ on 39 bits the exponent is **34**. The chess-line scan has its own arithmetic quotient, determined below; choosing those five cyclic blocks on its 39 abstract bits would impose extra structure. [Actual scan quotient](CHESS-ROW-ADDITION.md)
