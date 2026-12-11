# The three-pairing tensor is an exact fixed point of the Collatz plane transfer

For four dyadic isometries $F_1,\ldots,F_4$, let
$$
 E_h(F_1,F_2,F_3,F_4)
   =2^h\Pr\left[\bigoplus_{i=1}^4 F_i(X_i)=0\pmod {2^h}\right],
 \qquad X_4=X_1\oplus X_2\oplus X_3,
$$
where the first three raw addresses are independent and uniform modulo $2^h$, and the XOR equality is on the low $h$ bits. For two codes define the **mixed finite-edit probabilities**, including zero masks,
$$
 K_{ij}(u,s)=\Pr[F_i(X)\oplus F_j(X\oplus u)=s],
 \qquad u,s\in\mathbb Z_{\ge0}.
$$
This equality concerns complete words with Haar input; $K_{ij}=K_{ji}$ by exchange of endpoints. Set
$$
 \mathcal A(F_1,F_2,F_3,F_4)=
    \langle K_{12},K_{34}\rangle+
    \langle K_{13},K_{24}\rangle+
    \langle K_{14},K_{23}\rangle
$$
using entrywise sums of products. All infinite sums below are nonnegative. For a single code this is $3(1+\|K_F\|_{\rm HS}^2)$ in the convention omitting zero masks. [Rational slope theorem](RATIONAL-DOMINANCE.md) · [Finite two-child identity](SIBLING-ENERGY.md)

**PROVED.** For *all* dyadic isometries the three-pairing tensor obeys the exact same one-bit recursion as the unrestricted plane energy. Write $F_i(2x+e)=2F_{i,e}(x)+(e\oplus\eta_i)$, with $e\in\{0,1\}$. For any four-code statistic $H$ put
$$
 (\mathscr R H)(F_1,F_2,F_3,F_4)=
 \frac{\mathbf1_{\oplus_i\eta_i=0}}4
 \sum_{e_1\oplus e_2\oplus e_3\oplus e_4=0}
 H(F_{1,e_1},F_{2,e_2},F_{3,e_3},F_{4,e_4}).
$$
Then $E_{h+1}=\mathscr R E_h$, $E_0=1$, and
$$
                      \mathscr R\mathcal A=\mathcal A.
$$
In fact each of the three pairings separately obeys the fixed-point identity. For example $K_{12}(2u+p,2s+t)$ vanishes unless $t=p\oplus\eta_1\oplus\eta_2$. For that $t$ its value is $\tfrac12\sum_e K_{1e,2(e\oplus p)}(u,s)$, where the subscripts denote the corresponding children. On multiplying by the expansion for $K_{34}$, summing over $p$ matches exactly the eight allowed four-bit tuples and gives the factor $1/4$. The finite energy recursion follows by conditioning on the very same eight tuples; its factor is $2/8$ because of the normalization by $2^h$.

**PROVED for compatible arithmetic sections.** Suppose $F_i(x)=Q(a_i x+b_i)$, where the $a_i$ are rational odd 2-adic units with every ratio $a_j/a_i$ an integral power of three. Assume for each pair there exists an ordinary integer $n_{ij}$ such that
$$
         b_j+a_j n_{ij}-(a_j/a_i)b_i\in\mathbb Z[1/3].
$$
This includes the native, the rational winner and its $27$-denominator challenger in the same family. Then
$$
        \liminf_{h\to\infty} E_h(F_1,F_2,F_3,F_4)/h
                 \ \ge\ \mathcal A(F_1,F_2,F_3,F_4).
$$

To prove this, first distinguish the pairing $12\mid34$, fix a finite set $D$ of input masks containing zero, and seed width $r$ larger than their bit lengths. Require the first and second raw vertices to differ by $d=u\oplus2^k d'$ with $u\in D$, $r\le k<h$ and $d'$ odd. The third and fourth raw vertices then have the same difference. At the respective low seeds $A,B$, retain the two mixed edits $F_1(X)\oplus F_2(X\oplus u)$, $F_3(Y)\oplus F_4(Y\oplus u)$ when both have closed to the same finite $s$ and $A\oplus B,A\oplus B\oplus u\notin D$. Closure means the remaining maps along each edited pair are identical. Almost surely every finite mixed output edit has such a cylinder: equality of the two remaining parities implies equality of the arithmetic states, and two genuinely different affine maps agree on at most one point.

Above bit $k$ the seed-pair contribution is exactly $4^{-r}$ times the inner product of the two mean odd derivative matrices over the refinements of $A,B$, now for the codes $F_1,F_3$. Their section lists can be matched on a proportion $m_k\to1$. In fact allowed translations $n$ for the two arithmetic addresses form the coset $n_{13}+q\mathbb Z$ with $q$ the prime-to-three denominator of $a_3$. Since $q$ is odd one can arrange $B-A+2^rt\in n_{13}+q\mathbb Z$ for an ordinary $t$. Pair refinement indices $i,i+t$, discard wraparounds, and use almost-sure absorption for these two translated rational starts. The common subaverage has row sum $m_k$, and its Frobenius square is at least $m_k^2$. This is the translated-list proof of the diagonal inequality with distinct codes on the two edges. [Mixed arithmetic absorption criterion](FORWARD-DENOMINATORS.md)

Sum over $k$ and take the lower limit after dividing by $h$. The two forbidden low coincidences cost at most $2|D|/2^r$ for any one $u$, and increasing $r$ exhausts the agreeing finite edits of the independent starts. Then increase $D$ to get $\langle K_{12},K_{34}\rangle$. Before taking limits apply the same counting simultaneously to the distinguished pairings $13\mid24$ and $14\mid23$ with the same $D,r$. They are disjoint: exactly one direction lies in the chosen union of seed cylinders around $D$. Summing proves the theorem. No interchange of an infinite signed series is used.

## Consequences for the slope question

For two compatible sections $F,G$, let $B_{F,h},B_{G,h}$ be their normalized ordinary derivative tables. Then the mixed result gives the all-width asymptotic lower bound
$$
 \liminf_{h\to\infty}h^{-1}\langle B_{F,h},B_{G,h}\rangle
 \ \ge\ \langle K_{FF},K_{GG}\rangle+2\|K_{FG}\|_{\rm HS}^2 .
$$
Indeed the finite scalar is $E_h(F,F,G,G)$ by reparametrizing the four raw addresses. The same finite energy equals the squared norm of the mixed derivative table. The second term uses actual cross-code edits and is independent information from the two diagonal censuses.

Conversely, trying to improve $\mathcal A$ by splitting the root, bounding each child configuration by *its full finite-atom coefficient*, and summing gives **exactly $\mathcal A$ after every finite number of splits**. This follows algebraically from the fixed-point identity. Consequently this tensor recursion on its own cannot amplify an exact atom bound into a stronger coefficient. One can sharpen a numerical certificate by counting more atoms. A proof of a coefficient strictly larger than the full atom value needs another contribution.

For a direct formulation of the remaining issue set $z(F_1,F_2,F_3,F_4)=2\mathbf1_{\oplus\eta_i=0}-1$. At every finite depth
$$
 E_{h+1}-E_h=\mathscr R^h z,\qquad
 E_h/h=1/h+h^{-1}\sum_{j=0}^{h-1}\mathscr R^j z.
$$
For four identical codes the left increment is nonnegative, although $z$ can have either sign after splitting. Proving the proposed $11/3$ at the native root therefore requires an exact Cesàro limit of the iterated signed observable. The three-pairing formula supplies a fixed point and a lower bound, with a separate proof needed to control contributions escaping all fixed edit windows.

## An exact arithmetic grading kills entire mixed moments in every width

**PROVED.** Let $p\ge2$ be any **even** number of sections $F_j(x)=Q(a_jx+b_j)$, with arbitrary odd 2-adic slopes and arbitrary 2-adic offsets. Put $E_h^{(p)}=2^h$ times the probability of output XOR zero when the $p$ raw addresses are uniform subject to XOR zero at width $h$. If $\prod_j a_j\equiv3\pmod4$, then for every $h\ge1$
$$
 E_h^{(p)}=\begin{cases}2,&\sum_j b_j\equiv0\pmod2,\\0,&\sum_j b_j\equiv1\pmod2.\end{cases}
$$
Thus the entire growing part of the even Walsh tensor vanishes on every tuple containing an odd number of slopes congruent to 3 modulo 4. For $F_2=Q((x-2)/9)$ and $F_3=Q((x-14)/27)$ the $3+1$ and $1+3$ mixed fourth moments are both **exactly 2 at every positive width**. This includes every raw plane, and contrasts with their $2+2$ mixed moment, whose lower slope is already greater than 2.59 below.

Here is a single frequency involution behind all even orders. At width $h\ge2$ set $n=2^{h-1}$ and $H=n/2$. Let
$$
 W_F(i,j)=2^{-h}\sum_{x<2^h}(-1)^{i\cdot x+j\cdot F_h(x)},\qquad
 \tau(i,j)=(i\oplus H,\ j\oplus(n-1)).
$$
Low and high conductors must agree at the top bit for $W_F$ to be nonzero, since $F_h$ commutes with its flip. On the block where both top bits equal one, the pointwise identity is
$$
 W_F(i,j)=\chi_4(a)(-1)^{i_{h-2}+j_{h-2}}W_F(\tau(i,j)),
 \qquad \chi_4(a)=(-1)^{(a-1)/2}.
$$
Indeed write the last two output bits from the section above a fixed $(h-2)$-bit raw prefix. They are $Q_2(a3^m z+t)=a3^m z+t\pmod4$, where $m$ counts the odd steps in that prefix. Flipping the raw bit $h-2$ changes the same output bit and changes the top output bit by
$$
 (a-1)/2+\operatorname{wt}(F_{h-1}(x))+x_{h-2}\pmod2 .
$$
Changing $x$ by that flip in the Walsh sum gives the formula. The map $\tau$ is a fixed-point-free involution, and its displayed common sign is the same on the two labels. Therefore the product of $p$ spectra cancels in every $\tau$-pair under the stated slope parity. The sum over all frequency pairs of this product is exactly $E_h^{(p)}$ by character orthogonality. At even order the common sign also cancels. Only the lower block remains, equal to the previous width's sum. Width one gives the two stated constants directly. This also explains the signed-face involution in the [three-bit correction criterion](RATIONAL-DOMINANCE.md#ten-signed-counts-decide-every-three-bit-top-correction-including-the-affine-children).

The native code and $F_2$ give another exactly solvable sector. At width two their output words are respectively $x$ and $x\oplus2$. Among any even number of these codes, odd multiplicity of $F_2$ makes the full XOR test impossible at **every** $h\ge2$. Consequently a fair, independently chosen native or $F_2$ label at each of four corners gives the exact averaged energy $(E(Q)+6E(Q,Q,F_2,F_2)+E(F_2))/16$ for $h\ge2$. By Cauchy–Schwarz on the derivative matrices this is at most half the larger diagonal energy. For a fair mixture of $F_2,F_3$ the same formula gains the constant 1, coming from the eight odd-multiplicity tuples of energy 2. Independent label resampling and choosing one common section for all four corners therefore have measurably different effects.

The arithmetic grading is also visible in finite edits. If $a_j/a_i=3^k$ and $K_{ij}(u,s)>0$, then $g_i-g_j=k$ when an edited pair coalesces, since the two residual affine slopes then agree. Therefore a given finite output mask $s$ of weight $w$ obeys
$$
              \sum_{u\ge0} K_{ij}(u,s)\ \le\
                2^{-w}\binom{w}{(w+k)/2},
$$
with the right side zero for a noninteger or out-of-range lower index. Indeed on the changed positions the first word has exactly $(w+k)/2$ ones and the whole first word is Haar under inverse decoding. The inequality is sharp simultaneously for every mask below any prescribed width $r$: take inverse slopes $3^J$ and $3^{J-k}$ with both exponents at least $r$ and take integral inverse intercepts. For every pair satisfying the weight constraint, the high raw slopes then agree and the remaining ordinary arithmetic difference is an integer. Addition of an integer changes only finitely many Haar bits almost surely. In particular for four sections in the same triadic slope orbit with odd exponent sum, all three finite-atom pairings vanish individually because their output weights must have opposite parity. The constant-energy theorem evaluates the entire finite-width remainder in this sector.

One consequence for the rational winner is a fully nonnegative pairwise expansion. In the rational two-bit formula put $H(z)=Q((z+1)/3)$, $I(z)=Q(z+1)$, $M(z)=Q(z/9)$ and $J(U,V)=E(U,U,V,V)$ at width $h-2$. For $h\ge3$ it reads
$$
 E_h(F_2)=\tfrac12E(H)+\tfrac34[J(H,I)+J(H,M)]
                +\tfrac1{16}[E(I)+6J(I,M)+E(M)].
$$
The apparent signed $E(H,H,I,M)$ term in expanding the square vanishes exactly, since the four root parity shifts are $1,1,1,0$. This identity uses only the same-color energies and the nonnegative scalar products of derivative tables. [Full two-bit transfer](RATIONAL-CARRY.md#a-finite-transfer-for-the-unrestricted-four-corner-energy)

## Measured mixed certificates

**FINITE-EXACT.** Contract the complete kernels on **all raw masks** and output masks $0\le s<2^{14}$. This gives the following rigorous lower coefficients for $E_h(F,F,G,G)/h$ in the lower limit. The zero mask is included.

| $F,G$ | Finite coefficient | Decimal |
|---|---:|---:|
| Native and $F_2$ | $121578229/100663296$ | 1.207771192 |
| Native and $F_3$ | $875400529/805306368$ | 1.087040366 |
| $F_2$ and $F_3$ | $8358365507/3221225472$ | 2.594778161 |

For the mixed kernel at output edit $s$, compare the two inverse arithmetic starts $3^j Q^{-1}(w)+k$ and $3^{j'}Q^{-1}(w\oplus s)+k'$. At fixed width $r$ with $s<2^r$, their raw upper slopes agree exactly when the two word weights satisfy $g-j=g'-j'=:l$. Unequal positive slopes have no finite raw edit almost surely by the affine non-atom calculation. If the slopes agree, the affine difference is integral precisely when the two canonical native endpoints $t,t'$ agree modulo $3^{\max(l,0)}$. Writing the two raw low representatives and their integer carries via $3^ja+k=2^r b+d$, $3^{j'}a'+k'=2^r b'+d'$, the remaining signed carry is $b'-b+(t-t')/3^l$. The low cell is $(d\oplus d',s)$, and the high part is ordinary addition by that carry on a Haar input. Contract the previously derived carry Gram on each cell, retaining its full law. Run `python3 -B rational_mixed_kernel.py 14` from this directory. [Mixed replay](rational_mixed_kernel.py) · [Carry Gram derivation](RATIONAL-CARRY.md)

## Odd-weight output errors have a constant normalized count in the native problem

**PROVED.** For an even tuple of affine sections let $D_h=\bigoplus_iF_{i,h}(X_i)$ be the output error on a uniform raw XOR-zero tuple. Put $E_h(s)=2^h\Pr(D_h=s\bmod2^h)$. Whenever a prescribed lower syndrome $s$ at width $h\ge1$ satisfies
$$
          \chi_4\Big(\prod a_i\Big)\,(-1)^{\operatorname{wt}(s)}=-1 ,
$$
the next error bit is a fair coin conditional on this lower syndrome. This remains true after conditioning on all the **pairwise** lower raw and output XOR differences at the named corners, whenever the conditioning event has positive probability. Indeed, translating every lower raw corner by its top bit preserves the raw constraint, all these pairwise differences and $s$. The single-corner formula above changes the sign of the next combined output bit by exactly the displayed product: the raw top bits XOR to zero, and the parity of the sum of the lower output weights is $\operatorname{wt}(s)\bmod2$. The free upper raw bits have zero combined XOR. The translation pairs the two possible next-bit verdicts.

The arithmetic sign gives a state variable for this process. In one bit each child slope is $a_i3^{y_i}$, with $y_i$ the bit emitted at that corner. Thus the sign $\chi_4(\prod_i a_i)$ flips precisely when the next XOR test makes an error. It stays fixed along a passing branch. On the odd-sign sector the zero-syndrome energy itself gives the bounded fixed point $2\mathbf1_{\oplus b_i=0}$ (the indicator uses the low offset bits). Extending it by zero on the even-sign sector gives a nonnegative fixed point of the four-corner transfer on the affine family. Its restriction to compatible odd-sign tuples is independent of the finite-atom tensor, which vanishes everywhere there. The equation for fixed points therefore has genuinely different solutions on the full arithmetic family.

In particular for a single repeated code, including both native and rational diagonal energies, **every fixed finite odd-weight target has $E_h(s)$ exactly constant once all its nonzero bits are visible**. Following any syndrome history, the waiting time in further bits until the next set bit is geometric with success probability $1/2$ if the current syndrome has odd weight. This applies in particular immediately after the first error. It does not prescribe the waiting time before that first error, which is where the zero-syndrome slope lives.

Write $E_h=E_h(0)$, $E_0=1$, and let $M_j$ be the single-error count normalized at any width $h\ge j$, for the target $2^{j-1}$. Then
$$
 M_j=2E_{j-1}-E_j,\qquad
 2^h\Pr[\operatorname{wt}(D_h)=1]=\sum_{j=1}^h M_j
      =2+\sum_{j=1}^{h-1}E_j-E_h .
$$
The first equation splits the zero prefix at width $j-1$ into its two children, and the fair-bit theorem freezes the one-error child's normalized mass thereafter. For example the native target $4$ has $E_h(4)=3$ at all $h\ge3$. The target $2^{22}$ has normalized count **$72892203844725/1099511627776=66.2950731973\ldots$ at every width $h\ge23$**, from the two completed native totals. [Native finite census](RANDOM-TREE.md#the-complete-native-23-bit-holdout)

For each affine section the uniform four-corner decay bound gives $E_h/2^h\to0$. Iterating the first relation towards infinity yields a positive representation of the zero-error count,
$$
                        E_h=\sum_{l\ge1}2^{-l}M_{h+l}.
$$
For every finite $c\ge0$ the following are **equivalent** for such a repeated section:
$$
 \frac{E_h}{h}\to c,\qquad \frac{M_h}{h}\to c,\qquad
             \frac{2^h}{h^2}\Pr[\operatorname{wt}(D_h)=1]\to c/2 .
$$
The first implies the other two by the finite identities. From the second use the positive representation and dominated convergence. For the last implication write $L_h=\sum_{j\le h}M_j$. The last limit gives $M_h=L_h-L_{h-1}=o(h^2)$, with $M_h=O(h^2)$ uniformly. By the positive representation $E_h=o(h^2)$. The finite identity then yields $\sum_{j<h}E_j/h^2\to c/2$. The diagonal $E_h$ is nondecreasing, since it is a sum of nonnegative Walsh fourth powers and the preceding block is inherited. Its value divided by $h$ is squeezed between the normalized finite differences of the partial sums from $(1-\delta)h$ to $h$ and from $h$ to $(1+\delta)h$. Let $\delta\downarrow0$ to obtain $c$. In particular the native $11/3$ question is exactly equivalent to a single-output-error coefficient of $11/6$; proving that coefficient is still open. [All-width uniform decay input](SLOPE-TRANSFER.md)

### Every admissible native two-bit error has positive lower slope

For any repeated rational section covered above and any fixed finite syndrome $s$, translating the fourth output by XOR with $s$ changes only its first finitely many bits. Above a seed containing those bits its arithmetic sections are the same as before, so the translated-list proof gives
$$
 \liminf_{h\to\infty}\frac{E_h(s)}h\ \ge\
    3\sum_{u,v\ge0} K_F(u,v) K_F(u,v\oplus s).
$$
All three pairings are identical here, and the sums include zero masks. For the native code the canonical adjacent-input result gives $K_Q(1,1+2^j)=2^{-j}$ for every $j\ge2$. Consequently for every $2\le i<j$,
$$
   \liminf_{h\to\infty} E_h(2^i+2^j)/h \ge 6\,2^{-i-j}>0 .
$$
Use the two orientations $v=1+2^i,1+2^j$ of the same pair of atoms. An error containing bit zero or one is impossible because $Q_2$ is the identity. This gives an exact qualitative boundary for all targets of Hamming weight one or two: each allowed single error has a bounded normalized count, while **every allowed double error** has a linearly growing lower bound. For the smallest double error, $s=12$, the explicit bound is $3/16$. [Exact adjacent two-flip law](TWO-FLIPS.md#what-19-and-61-do)

### A renewal process inside the actual output XOR

**PROVED.** On a Haar raw XOR-zero quartet for any one repeated Collatz affine section, the output XOR has infinitely many set bits almost surely. If $T_j$ is the one-based position of its $j$th set bit, the waiting times $T_{2j}-T_{2j-1}$ are independent, identically distributed geometric random variables with parameter $1/2$ on $1,2,\ldots$. Each is independent of the syndrome history up to $T_{2j-1}$.

For the first assertion, each finite syndrome $s$ satisfies $\Pr(D_h=s)\le\Pr(D_h=0)$. Indeed, for every output Walsh character $\chi$ the characteristic function $\mathbb E\chi(D_h)$ is the sum of the fourth powers of the normalized Walsh coefficients of $\chi\circ F_h$, by the raw XOR relation. These values are nonnegative, so Fourier inversion is maximal at zero. Uniform affine survival decay then makes every specific eventually zero infinite word have probability zero. Their set is countable. The odd-weight fair-bit theorem now applies after every almost surely finite odd-numbered arrival, and remains in force through every further zero bit. Conditional on any such prefix the waiting time has law $\Pr(G=k)=2^{-k}$. Iterating at these stopping times proves independence.

Consequently, for $2m\le h$,
$$
 \Pr(\operatorname{wt}(D_h)\ge2m)
  \le \Pr[\mathrm{Bin}(h-m,1/2)\ge m] .
$$
Indeed $T_{2m}$ spends at least $m$ steps acquiring the odd-numbered arrivals, plus the sum of $m$ independent geometric waiting times. For the native map the first two output bits are always zero, so one may use $h-2$ as the available length. In particular the upper density of errors is almost surely at most $2/3$ by the strong law for the independent gaps. The even-weight portions of the process retain the unknown waiting law before the first error.

**CONDITIONAL spatial prediction.** If $E_h/h\to c>0$, then, conditional on seeing exactly one output error by width $h$, its position divided by $h$ converges in law to the distribution on $[0,1]$ with cumulative function $t^2$. Indeed the exact conditional distribution through position $k$ is $\sum_{j\le k}M_j/\sum_{j\le h}M_j$. Both sums grow as $c$ times the square of their upper endpoint divided by two. This tests the *shape* of a proposed linear regime; the coefficient $11/3$ cancels from this conditional statistic.
