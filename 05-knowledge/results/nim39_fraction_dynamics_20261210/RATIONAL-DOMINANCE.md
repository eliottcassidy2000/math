# What the finite-edit tensor proves for rational affine Collatz sections

Write $F(x)=Q(ax+b)$ on binary integers, with $a$ any **rational odd 2-adic unit**, and $b$ any 2-adic integer. If $N=2^h$, let $E_h(F)$ be the number of ordered triples whose four-corner XOR survives at width $h$, divided by $N^2$. For ordinary nonnegative integer masks put
$$
 K_F(u,s)=\Pr[F(X)\oplus F(X\oplus u)=s],
$$
where $X$ has Haar measure and this equality concerns complete binary words. The positive-mask matrix omits the entry $K_F(0,0)=1$.

**PROVED.** For every such rational slope,
$$
 \liminf_{h\to\infty} E_h(F)/h\ \ge\
          3\left(1+\sum_{u,s>0}K_F(u,s)^2\right).
$$
The alternative $+\infty$ is included. For $F_2(x)=Q((x-2)/9)$ the exact inverse carry census through output width eleven gives a lower bound of $6841975/1048576=6.52501583\ldots$ on the slope of the **unrestricted** energy. This triples the corresponding single-direction certificate, and exceeds the proposed native slope $11/3$. If the native limit is $11/3$, this alone proves eventual strict dominance of the rational section over the native one. The inequality does not compare the rational section to all affine competitors. [Exact eleven-bit carry census](RATIONAL-CARRY.md#coarsened-ternary-endpoints-and-the-actual-edit-kernel) · [Native three-direction theorem](NATIVE-SLOPE-KERNEL.md) The larger complete carry census through width 17 raises the rational coefficient to 6.60119 and its $27$-denominator challenger to 6.70386. [Rival and complete-kernel comparison](AFFINE-CHALLENGERS.md) Polarization gives an all-width fixed point and an exactly constant sector of the mixed Walsh tensor. [Three-pairing transfer and grading](RATIONAL-DOMINANCE-TENSOR.md)

## Matching translated prefix lists

Write the reduced denominator of $a$ as $3^j q$ with $\gcd(q,6)=1$. For almost every address and every integer shift $n$, the words $F(X)$ and $F(X+n)$ differ finitely precisely when $q\mid n$. When this holds the arithmetic sections coincide on a sufficiently long raw prefix. Indeed, after their finite output difference the two accelerated Collatz states are equal by injectivity of $Q$. On each fixed raw cylinder the states are affine functions of the remaining input. Equality of two distinct affine functions holds on at most one point. Discarding countably many exceptional points shows that almost-sure equality occurs on the whole cylinder. This also shows that each atom with a finite input mask and finite output mask is exhausted, up to a null set, by cylinders on which the edits have already closed. For that statement split into the finitely many ordinary displacements $(X\oplus u)-X$ prescribed by the low bits. [Arithmetic shift criterion and absorption](FORWARD-DENOMINATORS.md)

Fix a finite set $D$ of nonnegative candidate input masks containing zero, a seed width $r$ larger than their bit lengths, and $r\le k<h$. For each $u\in D$, keep ordered $r$-bit seeds $A,B$ for which the edits by $u$ have already closed with the same output mask $s$. Also require $A\oplus B,A\oplus B\oplus u\notin D$. Consider planes with distinguished input direction $d=u\oplus 2^k d'$, $d'$ odd. Their low output edits already agree. Above bit $k$ the count for this seed pair is
$$
 4^{-r}\langle\overline B_A,\overline B_B\rangle_{\rm F},
$$
where $\overline B_A$ is the mean of the odd-to-odd derivative tables of the remaining $h-k$-bit sections over all prefixes $A+2^r i$ of length $k$, and likewise for $B$. This follows by conditioning independently on the two raw prefixes and on the odd high direction. Each odd derivative table is doubly stochastic.

Choose an ordinary integer $t$ such that $q\mid B-A+2^rt$. Pair prefix $A+2^r i$ with $B+2^r(i+t\bmod 2^{k-r})$. Except for at most $|t|$ wraparounds these raw addresses differ by the same integer $n=B-A+2^rt$. For a Haar continuation of the first seed, comparing it with the continuation translated by $n$ therefore gives equality of the two high sections on a proportion $m_k\to1$ of indices. More explicitly, in the infinite continuation write $X=A+2^r Z$ and $X+n=B+2^r(Z+t)$. The finite closure event by depth $k$ has conditional probability tending to one on this seed, and on the non-wrapping indices both addresses have exactly the same raw tail above bit $k$. This proves identical section maps there, uniformly in the remaining width $h-k$. For $q=1$ one may take $t=0$. Allowing translated index lists is what removes the prime-to-three denominator obstruction for general rational slope.

The matched entries have a common subaverage $C$, normalized by the full list size. The entries of both means dominate $C$ termwise; every row of $C$ has sum $m_k$, so $\langle\overline B_A,\overline B_B\rangle\ge\|C\|_{\rm F}^2\ge m_k^2$. For fixed $D,r$, the sum over $k$ divided by $h$ therefore has lower limit at least one per admissible seed pair, before its weight $4^{-r}$.

The restrictions on $A,B$ place exactly one of the three plane directions in the union of seed cylinders around $D$ and exclude degenerate planes. The first differing bit above the distinguished center uniquely determines $k$. The restriction is unchanged by permuting the ends of the two parallel edges and interchanging the edges. Each retained unordered plane has eight ordered descriptions using the distinguished direction and twenty-four in total, giving the multiplier three. Let $r\to\infty$. Per $u$ the two excluded coincidences of seeds cost at most $2|D|/2^r$, and the probability of two closed edits agreeing tends to $\sum_{s\ge0}K_F(u,s)^2$ since the two addresses are independent. Finally increase $D$. These arguments only charge the finite atoms and apply when some finite input masks also have diffuse output mass. An arbitrary irrational slope need not admit a nonzero common integer translation taking its input displacement into $\mathbb Z[1/3]$; the matching argument is specific to rational slopes.

## Ten signed counts decide every three-bit top correction, including the affine children

Fix $h\ge5$, put $n=2^{h-1}$, $M=n/4$, and take any affine section $F(x)=Q(ax+b)$ at width $h$. For a raw address $x$, let $\pi x=(u,v,w)$ be its three bits at positions $h-3,h-2,0$, respectively, indexed from zero. For any Boolean function $g$ on these three bits, postcompose the **inverse** section with the involution $x\mapsto x\oplus n g(\pi x)$. Only $g$ modulo affine Boolean functions matters to the energy, leaving sixteen possible classes. This operation includes the four distinct arithmetic lifts of the lower affine symmetry orbit. Modulo raw binary-affine transformations their $g$ are
$$
                  0,\quad uv,\quad vw,\quad uv+vw+uw.
$$
Indeed representatives of the arithmetic transformations are $T_{\alpha\beta}(x)=(1+2M\beta)x+M\alpha$ with $\alpha,\beta\in\{0,1\}$. Their reductions are affine for XOR at width $h-1$. All four classes are distinct at width $h$ by the sixteen-parameter symmetry classification. Direct addition toggles the two bits $u,v$ by affine functions, and the top-bit carry has quadratic part $\alpha uv+\beta vw+\alpha\beta uw$. Applying an invertible raw binary-affine map removes the affine terms in those outputs. The four representatives exhaust the fiber by the reduction of the finite parameter orbits. [Arithmetic parameter symmetries](SECTION-SEARCH.md#sixteen-equivalent-input-parameters)

**PROVED.** Count the ordered lower raw planes $(x,x\oplus d,y,y\oplus d)$, including degeneracies, which survive $F_{h-1}$, and denote their number by $C$. Use representatives below $n$ at all four raw corners, let $c(x)$ be the top bit of $F_h(x)$, and weight a surviving lower plane by $\sigma=(-1)^{\sum c(x_i)}$. Its projected corners in $\mathbb F_2^3$ have affine rank at most two. Write $S_*$ for the total signed weight in ranks zero and one, and $S_P$ for each of the fourteen affine two-planes $P$. Then the full raw numerator after applying correction $g$ is exactly
$$
        4\left[C+S_*+\sum_P(-1)^{\sum_{z\in P}g(z)}S_P\right].
$$
Indeed each lower quadruple has eight raw XOR-zero lifts. Compatibility with the top-bit flip makes all eight upper-output XOR tests equal, so the sign decides whether it contributes zero or eight. Changing the inverse raw top bit is equivalent to toggling the forward top parity bit by $g$ on the lower raw address. For rank below two every projected point occurs with even multiplicity. In particular $S_P>0$ on all fourteen faces suffices for strict maximality among all fifteen nontrivial corrections; every nonaffine three-bit function has nonzero second derivative on some affine two-plane.

**All-width equalities between faces.** Four of the seven parallel pairs always have equal signed totals. They are precisely the four orientations on which the projection $(u,w)$ has rank two; equality is asserted for those four, with possible additional accidental equalities. Translate all four lower raw vertices by $n/2$ under XOR. This flips $v$ and preserves the lower test since $F_{h-1}$ commutes with top-bit flip. Its effect on the sign at one corner can be computed from the remaining two-bit section. Fix the low $h-2$ raw bits there and let $m$ be the number of odd output bits seen. The two-bit section is $z\mapsto Q_2(a3^m z+t)=a3^m z+t\pmod4$. Flipping $v$ changes its high output bit by $(a-1)/2+m+t\pmod2$. This follows by evaluating the two outputs at $z=0,1$. Since its low output bit is $t+v\pmod2$, the single-corner sign change is $(a-1)/2+\operatorname{wt}(F_{h-1}(x))+v\pmod2$. Summing on a surviving plane gives zero. On any projected plane with independent $(u,w)$, flipping $v$ interchanges the two parallel cosets, proving equality. Thus the actual correction comparison needs only **ten** face weights.

For replay let $p=\pi(d)$ and $q=\pi(x\oplus y)$. Store the three minors of $p,q$ in the order $uv,vw,uw$, with weights $1,2,4$. A nonzero value labels the linear orientation. One pass counts signed totals per orientation; a second sign inserts the cubic function $uvw$, the indicator at $(1,1,1)$. These two sums recover the separate coset totals by a half-sum and half-difference. The checker scans each unordered edge once at fixed $d$ and groups by lower output XOR. The four sides in the resulting squared bins restore the correct orientation factors. It independently tests all sixteen corrected permutations at widths 5–8, including the four arithmetic transformations. [Exact checker](rational_dominance.cpp)

**FINITE-EXACT.** On the rational section $Q((x-2)/9)$ **every one of the fourteen signed face totals is positive at every width from 9 through 18**. The rational continuation therefore wins even against all 15 nonaffine Boolean top corrections supported on these three bits. At width eight one face has signed weight $-192$, although the rational continuation still wins its local comparison. At width five the arithmetic translation already beats it, 11,456 to 10,688. These two failures distinguish sufficiency of the face-positivity criterion from the actual energy inequality.

| Width | Smallest of the 14 face weights | Rational numerator | Largest other numerator over all 15 corrections |
|---:|---:|---:|---:|
| 9 | 384 | 7,567,808 | 7,342,784 |
| 13 | 169,056 | 3,582,703,040 | 3,554,638,016 |
| 16 | 3,935,520 | 314,446,524,352 | 313,898,593,984 |
| 17 | 10,847,904 | 1,375,067,096,768 | 1,373,570,388,416 |
| 18 | 23,609,088 | 5,973,453,711,040 | 5,969,073,198,016 |

Compile with `c++ -O3 -std=c++17 rational_dominance.cpp -o /tmp/rational-dominance` and run `/tmp/rational-dominance 5 18` from this directory. The claim that all ten independent face weights remain positive was tested at the next two widths below. Even permanent local dominance would leave a separate comparison against competitors with a different lower parent.


### The positive-face forecast fails at width 19

**Frozen before the two larger counts.** I predicted that all fourteen signed faces would remain positive at widths 19 and 20, and that the normalized gap to the strongest other local correction at width 20 would fall between 0.020 and 0.043.

**REFUTED, face prediction. FINITE-EXACT, full local comparison.** At $h=19$ the projected orientation whose three minors $uv,vw,uw$ all equal one acquires total signed weight **$-8{,}202{,}624$**. Its two parallel faces each have weight $-4{,}101{,}312$, in accordance with the arithmetic pairing. The true rational lift nevertheless wins all fifteen nonaffine local corrections. Its raw numerator is $25{,}796{,}415{,}855{,}296$, the largest other is $25{,}783{,}552{,}680{,}896$, and the normalized gap is $0.04679595586\ldots$.

The reason a negative face does not produce a larger corrected energy is explicit. Any quadratic correction $q\ne0$ flips **four** of the seven orientation totals, namely the four nonzero minors vectors $r$ with $q\cdot r=1$. A cubic correction flips **one face from each of the seven parallel pairs**, since the cubic monomial has odd total parity on the cube. Thus the sum of the four smallest orientation totals being positive, together with positivity of the sum of the seven smaller face weights (one minimum per pair), is a weaker sufficient criterion for all fifteen comparisons. At width 19 these two lower margins are $1{,}607{,}896{,}800$ and $55{,}988{,}413{,}152$, respectively. At width 20 the same two faces have weight $-300{,}153{,}888$ each. All other faces remain positive. The rational numerator $110{,}829{,}796{,}780{,}480$ beats the closest other correction, the arithmetic translation, with numerator $110{,}791{,}826{,}835{,}136$. The normalized gap **$0.03453346412\ldots$** lies inside the frozen interval. The two relaxed signed lower margins are $4{,}746{,}243{,}168$ and $225{,}034{,}383{,}648$. Reproduce both held-out rows with `/tmp/rational-dominance 19 20`. The local arithmetic ordering remains open in unbounded width.

## One scalar four-heap experiment with an all-horizon rational optimizer

**PROVED.** There is an explicit distribution of output edits under which the total unmarked collision probability over **all** affine sections is uniquely maximized by $Q((x-2)/9)$ and its raw complement. The experiment keeps the original four-heap XOR verdict. It changes the sampling law for the output direction.

Start at level $t=2$. Sample two independent uniform $t$-bit words. Advance to level $t+1$ only if both words are zero; otherwise select the output edit $s_t=1+2^{t-1}$. For a finite horizon $L\ge3$, always select $s_L$ upon reaching it. Having chosen the edit, sample two independent Haar parity words, edit both by $s_t$, and decode the resulting four corners. The event is equality of the two complete raw XOR differences. Its probability is one scalar, the weighted sum of the unmarked inverse collision probabilities $C_{s_t}$. At every finite horizon the exact maximizers have slope $1/9$ and inverse intercept $k=-b/a\equiv2\pmod{2^L}$, or are their precompositions by raw binary complement. At infinite horizon only the two stated maps remain.

The [all-level inverse-collision comparison](RATIONAL-CARRY.md#the-unmarked-two-flip-collisions-select-the-entire-2-adic-map) gives gaps in the first differing coordinate of at least $1/6$ at $t=2$, $1/48$ at $t=3$, and $8/(3\cdot4^t)$ at $t\ge4$. These include competition from different slopes in the first two steps. Write $p_t=4^{-t}$ and $r_t=\prod_{j=2}^{t-1}p_j$. The total possible future advantage of any rival is at most $r_tp_t$, since a collision has probability at most one. For each of the three gap formulas $\Delta_t$, one has $(1-p_t)\Delta_t-p_t\ge p_t/4$. Thus a first mismatch at $t$ gives scalar advantage at least
$$
                        r_tp_t/4=2^{-t(t+1)} .
$$
The same lower bound holds at the forced terminal step. Convergence and almost-sure stopping are immediate. Giving every output direction equal weight poses the unrestricted energy problem; this sparse law supplies a scalar theorem for a different, fully specified observable.

**A finite-board version at slope $1/9$.** Fix $L\ge3$ and run the finite-horizon experiment on ordinary $H$-bit parity words, comparing the entire $H$-bit raw XORs. For
$$
              H\ \ge\ L+(2L+5)\big[L(L+1)+8\big]
$$
every intercept $k\equiv2\pmod{2^L}$ beats every intercept outside that class. The exact comparison at complete-word precision has margin at least $2^{-L(L+1)}$. For each $t\le L$ the uniform finite-carry bound in the [finite-precision inverse comparison](RATIONAL-CARRY.md#a-finite-precision-certificate) bounds the excess of the finite collision probability over its limit by
$$
 2\left(2^{-\lfloor(H-t)/4\rfloor}+2^{1-\lfloor(H-t)/(2t+5)\rfloor}\right)+18\cdot2^{-(H-t)}.
$$
The same derivation at $t=2$ has only the two unequal-weight slopes $9,1/9$ and the integral equal-weight branch. The displayed choice of $H$ makes this bound smaller than the margin simultaneously for all $t\le L$, hence also for their convex mixture. The finite comparison selects the stated intercept bits; it leaves the ordering of continuations within that cell undetermined.
