# Four independent gaps for an exact successor and a simultaneous sevenfold count

**PROVED with finite certificates.** Let $0<\epsilon<1/2$. For every sufficiently large $X$, the number of presentations of
$$
               L,\quad L+2,\quad 7L,\qquad X<L\le X+W
$$
by triples of strong tournaments on $O(\log X)$ vertices is $\gg_\epsilon W(\log X)^4$ for $X^{\theta+\epsilon}\le W\le X$, where $\theta<0.39522$ is the [inverse lattice exponent](chan-pak-inverse-reversal-lattice.md#sharpening-the-exponent-by-pairing-binary-digits). The lower tournaments can all be taken pairwise nonisomorphic. If $W\ge X^{1/2+\epsilon}$, there is $\delta_\epsilon>0$ such that prescribing any odd $L\equiv z\pmod{2M}$ for $M\le X^{\delta_\epsilon}$ still gives $\gg_\epsilon (W/M)(\log X)^4$ presentations.

This gives a divergent local first moment for simultaneous sevenfold lifts, compared with the [subunit first moment for A and C alone](chan-pak-seven-unrestricted-cube-root.md#how-many-of-the-ordinary-integers-can-this-reach). It counts different tournaments, permitting repeated integer answers. No assumption of primality of $L$ or independence of the outputs is made.

## Cancellation at the ordinary integer level

Take an ordinal sum of tagged cores and one apex beating precisely the tagged vertices. Use the [ordinal selector](../05-knowledge/results/chanpak_core_offsets_and_fiber_grammar_20261114/ORDINAL_SELECTOR.md) in the [port notation](chan-pak-primitive-port-growth.md#the-two-readings-of-an-ordinal-word), writing $k$ for the count with apex, $g$ without it, $f$ for the two-path count, $P,Q$ the two marked split counts, $S$ the full count ending tagged and $T$ the full count starting untagged. The identities needed are
$$
 g_{AB}=g_Ag_B,\quad f_{AB}=f_Af_B,\quad
 P_{AB}=f_B P_A+g_A P_B,\quad Q_{AB}=g_B Q_A+f_A Q_B,
$$
$$
 k_{AB}=g_B k_A+g_A k_B-g_Ag_B+P_AQ_B+S_A T_B.
$$
In particular take two versions of a core sharing $(g,f,P,Q)$, with no requirement that $S,T$ agree. Require the preceding vertex to be an untagged singleton and the following vertex to be a singleton with tag $b$. Then $S$ of the left segment is zero, and $T$ of the right segment equals $(1-b)$ times its $g$. The change in the global count is the change in $k+(1-b)S$ times the product of all other ordinary $g$'s. This is a way to use pairs that fail the six-coordinate test without losing the cancellation.

Start with a nonempty tagged transitive prefix given by an unpadded positive **even** binary integer $n$ (wins of the apex are ones, high bit first). Use four eight-vertex cores in this order. Follow core $i$ by a transitive spacer of length $s_i\ge 2$ with the indicated first tag $b$ and last tag zero. Every other spacer bit is arbitrary. End with the [A terminal or its companion](chan-pak-remarking-23-and-seven.md#simultaneous-ordinary-counts).

| $g_i$ | $f_i$ | $P_i$ | $Q_i$ | $b$ | $(k,S)$ lower | $(k,S)$ changed | $d_i$ |
|---:|---:|---:|---:|---:|---|---|---:|
| 17 | 896 | 339 | 135 | 0 | 69,17 | 65,17 | 2 |
| 25 | 1216 | 298 | 757 | 0 | 229,0 | 233,0 | −2 |
| 131 | 3224 | 2080 | 2038 | 1 | 1587,42 | 1591,0 | −2 |
| 661 | 8848 | 2917 | 5017 | 0 | 2513,257 | 2499,255 | 8 |

Here the local change in $k+(1-b)S$ is $-2d_i$. The [checker](../04-computation/experiments/chan_pak_four_gap_lift.py) supplies literal out-neighbor masks and verifies all entries by subset recursion. Run

    python3 -B 04-computation/experiments/chan_pak_four_gap_lift.py

Put $J=17\cdot25\cdot131\cdot661=36801175$. The terminal A has $(g,Q,T,k)=(29,91,29,49)$. Switching to A plus changes only $k$ among these entries and adds two there. The full gain in half units on switching all five cores is
$$
       J-29\sum_i d_i J/g_i
       =36801175-125556950+85378726+16293650-12916600=1 .
$$
Replacing just A in the original lower board by A7 multiplies all four terminal entries by seven, hence multiplies the full count by seven. Both conclusions hold for **every** allowed placement and every interior bit.

One way to search for such identities is to work backward from the unit. For chosen first two pairs set $x=g_1g_2-29(d_1g_2+d_2g_1)$, $y=29g_1g_2$. The remaining equality forces $xg_3g_4\equiv 1\pmod y$. Thus the first three choices determine $g_4$ modulo $y$ if $xg_3$ is a unit, and otherwise fail. In this example $y=12325$ exceeds the range $1\le g_4\le 661$ of interest, so only one final size needs testing. The displayed integer equality is the extra check on the quotient.

## Distinct presentations and window counts

The lower board is strong since the apex beats the first prefix vertex, this vertex beats all subsequent ordinary vertices, and in each terminal every ordinary vertex can get to an untagged one. This argument works for all three boards. Discard powers of two from the prefix. The apex is now intrinsically the unique vertex whose deletion leaves all strong components of size at most nine. Indeed after any other deletion there is a surviving tagged prefix vertex and a surviving untagged singleton in the fourth spacer (choose the fourth spacer to end in **two** zeros from now on). These vertices and the apex lie in a strong component containing all intermediate surviving vertices. Deleting the apex exposes the ordered strong components of the ordinary tournament. Every fixed core has a nonsingleton strong component since its $g$ exceeds one. Their known ordered lists identify the numbers of intervening singletons after subtracting any fixed end singletons of the cores themselves. Thus the prefix, four spacer lengths and all their tags are recovered up to isomorphism, irrespective of repeated readings.

Let $s=\sum s_i$. For each fixed choice after the prefix put $h=29J$ and $t=Q$ of that suffix. Its apex count $k$ satisfies $k\le h+t$. By the [prefix formula](chan-pak-parity-menu.md#a-smaller-condition-for-a-common-prefix), on even $n$ the full lower reading is
$$
      F(n)=k+(h+t)n-hP(n),\qquad P(2a+j)=P(a)+j(a+(a\bmod2)),\quad P(0)=0.
$$
Here $P(n)$ is the binary recurrence, separate from the marked split count. We have $t\asymp 2^s$ because the terminal contributes $91\cdot2^s\prod_i f_i$ to $Q$ and the full $f$ bounds $Q$. A positive fixed fraction of all spacer choices have $\gcd(h,t)=1$. Modulo 29 the terminal contribution is a unit and the other terms vanish. Modulo $J$ the free middle bits of the fourth spacer contribute consecutive binary values times a unit, since the coefficient is $29$ times the preceding $f$ product and a power of two. Indeed $\gcd(29J,\prod_i f_i)=1$. To use this fraction require all $s_i$ to tend to infinity.

For completeness the [reversal lattice estimate](chan-pak-inverse-reversal-lattice.md) on even addresses is uniform here with error $O((1+t)^C X^\theta)$ for an absolute $C$. The main term is
$$
               \frac W h\log\left(1+\frac{h}{2t+h}\right)\asymp W/2^s.
$$
To see the dependence, write $Q_0\asymp\sqrt X$ for the dyadic lattice scale and keep the same smoothing width and translation period as in that proof. Subtract $k$ from both thresholds. On a bounded enlargement of $0\le y\le Q_0/2$ the graphs $D/((h+t)Q_0-hy)$ with $D\asymp X$ have slopes uniformly bounded and second derivatives $\asymp (1+t)^{-3}/Q_0$. The horizontal perturbation is bounded by the old smoothing width since the denominator is $\gg Q_0$. The oscillatory second derivative estimate costs only a factor $O((1+t)^{3/2})$. The translation sums and the axis test are unchanged. For $t\le X^{o(1)}$ or a sufficiently small fixed power, the graphs stay away from $x=0$ by $\gg Q_0/(1+t)$, and inner and outer graphs are ordered whenever $W\gg(1+t)^2 X^\theta$. This suffices in our range.

Choose each $s_i$ independently in $[\eta\log_2 X,2\eta\log_2 X]$ for sufficiently small $\eta>0$ depending on $\epsilon$. Then $t\ll X^{8\eta}$ and this main term dominates the error and the $O(\log X)$ discarded addresses. Each length tuple supplies $\gg 2^s$ coprime tag choices, hence $\gg W$ presentations. The length tuples yield the stated fourth power.

For the residue assertion use the [address estimate](chan-pak-seven-unrestricted-cube-root.md#how-many-of-the-ordinary-integers-can-this-reach) restricted to even addresses. Explicitly take $R\asymp\sqrt X$ dyadic, $n=Ru+b$ with even $0\le b<R$, and let $v_b=h+t-h\sum_i b_i2^{-i-1}$. Then $F(n)=Ruv_b+O((1+t)\sqrt X)$ for both relevant ranges, so each approximating interval in $u$ has only $O(1)$ endpoint errors since $v_b\ge t$. Its length is $\gg X^{\epsilon-8\eta}$. Use aligned free-bit blocks of length $2^m\asymp X^{\epsilon/4}$, reducing $\eta$ if necessary. At nontrivial conductor $q\mid M$ not dividing $h$, the same [mixed-modulus estimate](chan-pak-binary-contact-windows.md#a-uniform-estimate-including-mixed-moduli) on the quadratic part of $(F-z)/2$ is uniform in all linear terms. When $q\mid h$ the linear slope $(h+t)R/2$ is a unit modulo $q$ by the coprime restriction. Thus the normalized character errors are $O(2^{-c m}+M2^{-m})$ for fixed $c>0$. Taking $\delta_\epsilon$ small, the relative errors including discarded fragments are $o(1)$ after inversion. Each tuple therefore supplies $\gg W/M$ presentations.

**OPEN.** A divergent mean cannot preclude an empty fiber. In particular a prime target could still be missing together with a large number of other prescribed answers. The unit cancellation solves the quotient for the *difference* of readings only.

## Exactly five independent questions for this family

With prefix, spacers and lengths fixed, allow any subset of the five changes (the four core replacements and the terminal plus choice). All 32 sums are distinct. Modulo $g_i$, the change in half units from the baseline isolates exactly bit $i$, since $29d_iJ/g_i$ is a unit there and every other step vanishes. Modulo 29 the last bit is isolated by $J$. Thus on this family the five independent fair bits are **functions of the single ordinary answer**. Together they recover it, and have entropy $5\log 2$ in nats. A prescribed residue pattern outside these two options at any place is impossible. Even an admissible pattern still has to pass the real comparison with the unique surviving height. This is a finite model of the remaining difficulty.
