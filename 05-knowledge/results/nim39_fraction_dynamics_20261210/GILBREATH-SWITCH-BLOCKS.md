# Where the parity switches have to be

**PROVED using the [finite prime rank panel](GILBREATH-TURN-RANK.md#a-prime-rectangle-common-to-every-endpoint-and-direction).** Use consecutive odd primes starting at 3, half-gaps $g_i=(p_{i+1}-p_i)/2$ and $A(t,x)=(D^t g)_x$ where $D$ takes absolute adjacent differences. Suppose a target of height at least two, at depth at least $268,599,296$ and column $0\le x\le16,384$, has a [positive stage](GILBREATH-SWITCH-RANK.md) starting at time $T$ with base in $\{1,4\}$ and ending at three. Choose one four in every four-run, and follow each actual larger-parent winner back to any common cut at time $u\le T$.

* A **single top source supplying a representative in every run** forces $T\ge134,135,807$. If that source supplies **every four**, then $T\ge134,168,575$. There is no height cap or bound on the number of payments. This strengthens the [two-exit consequence](GILBREATH-DOUBLE-EXIT.md#from-an-eight-on-the-prime-row) for these complete mergers. The exit theorem also controls individual groups inside a dispersed population.
* Put $B=16,384$, $h=\lfloor(T+1)/B\rfloor$. If the chosen ancestors at time $u$ can be covered by $C$ column intervals each of diameter at most $W$, then
  $$
                 B\le h+3+C\left(\left\lfloor\frac{T-u+W+1}{B}\right\rfloor+7\right).       \tag{1}
  $$
  In particular taking $u=W=0$ gives the following lower bounds for the number of distinct top sources. They apply to **every** choice of representatives.

| $T$ at most | 0 | 16,383 | 1,000,000 | 16,777,216 | 84,000,000 |
|---|---:|---:|---:|---:|---:|
| Sources at least | 2,341 | 2,048 | 240 | 15 | 3 |

The idea is to charge the **physical blocks** occupied by the switches. A dense cluster can fill all column residues in a single block but its high Pascal addresses are tied together. This is complementary to [counting residues](GILBREATH-PAIRED-MASKS.md). The shared carry is also the structural feature of the [dyadic carry bank](../../../research/gilbreath_shared_carry_all_borrows_exact_saturation_and_block_decoder_20261215.md). Here the observable is binary matrix rank, and the two carry choices of adjacent physical blocks satisfy a linear relation.

## Rank of the last stage with switches

The general statement uses an arbitrary binary label word $f$, adjacent XOR $\Delta$ and a rectangle in that word with dyadic width $B$ and first index $i_0$, written in row-major order. Let $\rho$ be its rank over $\mathbb F_2$ after differencing consecutive rows. Write $P_k(z)=\binom zk\bmod2$ on all integer arguments using formal series.

On a stage starting at $T$ of span $d$, the base parities are $\Delta^{T+1} f$ at positions $L,\ldots,L+d$. Thus the switches are the ones of $\Delta^{q} f$ at $L,\ldots,L+d-1$ with $q=T+2$. Let $N$ count the occupied physical blocks
$$
          [i_0+nB,i_0+(n+1)B),\qquad n\in\mathbb Z,
$$
and let $J$ count their connected components, that is, maximal strings of consecutive occupied blocks. If every later stage has constant base parity, then
$$
                             \rho\le h+N+J+3 .                          \tag{2}
$$
In fact (2) only needs $f$ on the rectangle to agree with the binomial interpolant of degree at most $q+d-1$ on the $q+d$ consecutive labels starting at $L$. This agreement follows because a later constant-parity stage has all its switches zero. Its next-order differences vanish on the enlarged interval, so the old interpolant already extends across the stage by the triangular difference rule. After the positive stage ending at three, the only possible later endpoint in the prime setting is two, since the heights decrease strictly and the target height is at least two. That stage has constant base parity by its difference gcd.

### Newton expansion by blocks

Write $F$ for the interpolant. Move the Newton origin left by $\delta=(L-i_0)\bmod B$ to $y=L-\delta$. This aligns its blocks with the panel. Put $D=d+\delta$ and $w_m=\Delta^q F(y+m)$ for $0\le m<D$. The first $\delta$ bits are unrestricted, in block zero. All other bits are the actual switch data. Newton interpolation gives
$$
 F(i)=\sum_{a<q}\alpha_a P_a(i-y)
       +\sum_{k=0}^{D-1}\left(\sum_{m=0}^{D-1}P_m(k)w_m\right)P_{q+k}(i-y).
$$
Indeed the coefficient at order $q+k$ is $\Delta^k w(0)$. The extra highest orders vanish by the degree bound.

Write $q=RB+s$, $D=QB+b$, with remainders in $[0,B)$. In panel coordinates $i-y=Bu+v$ where $u$ runs through consecutive integers and $0\le v<B$. Lucas applies to negative $u$ as well, by translating by a sufficiently large power of two. The terms of order below $q$ cost at most $h=\lfloor(q-1)/B\rfloor$ dimensions after differencing, since the vertical vectors are $P_j(u)$ for $0\le j\le h$, including the constant. The last partial block $QB\le k<D$ uses at most the two vertical vectors $P_{R+Q},P_{R+Q+1}$. Reserve both vectors even if the partial block is empty.

For $k=Bt+\ell$ with $0\le t<Q$ and $m=Bn+j$ with $0\le n<Q$, the two factors are
$$
 P_m(k)=P_n(t)P_j(\ell),\qquad
 P_{q+k}(i-y)=P_{R+t+\epsilon}(u)P_{(s+\ell)\bmod B}(v),
 \qquad \epsilon=1[s+\ell\ge B].
$$
Consequently all the bits of a given block $n$ together use just
$$
 U_n=\sum_{t=0}^{Q-1}P_n(t)P_{R+t},\qquad
 V_n=\sum_{t=0}^{Q-1}P_n(t)P_{R+t+1}
$$
as vertical vectors. In particular $V_n$ is unused if $s=0$. There is a further saving. Pascal's rule gives
$$
 V_{n-1}+V_n=U_n+P_n(Q)P_{R+Q}\quad(n\ge1),\qquad
 V_0+U_0=P_R+P_{R+Q}.
$$
Thus a string of $l$ consecutive occupied blocks costs at most $l+1$ dimensions, keeping all its $U_n$ and one $V_n$. Intersecting the actual occupied blocks with $[0,Q)$ cannot increase their number of components, since the only other possible index is $Q$. The unrestricted bits in block zero cost at most **one** additional dimension. If $s>0$, $P_R$ is already allowed by the low orders. If $s=0$ only $U_0$ is used. Including the two reserved tail vectors proves (2).

### From (2) to the ancestors

The quantity $N+J$ is monotone under adding occupied blocks. A new block can join at most two components. It is also subadditive for unions. An interval of $l\ge1$ sites meets at most $\lfloor(l+1)/B\rfloor+2$ blocks and these are consecutive.

The chosen ancestors occur in weak column order since each backward step stays or moves one position right. Sort the $C$ covering intervals by left endpoint, assigning each ancestor to the first interval that contains it. This partitions the representatives into at most $C$ consecutive groups. Each group lies on row $T$ in a column interval of diameter at most $T-u+W$. The switches strictly between its first and last representatives, indexed by the left position of each changing pair, therefore fit in an interval of at most $T-u+W$ sites. For coincident representatives this interval is empty. These internal switches cost at most $\lfloor(T-u+W+1)/B\rfloor+3$ per group in $N+J$. The remaining switches cost at most four per group since only the outer ends of the first and last runs in the group can contribute, with at most one switch per end. This proves (1) by the rank-$B$ panel.

For one source at the top take $C=1$ and $u=W=0$ to get $B\le 2h+10$. If all fours have that source, all switches fit together in at most $T+2$ sites, hence at most $h+2$ consecutive blocks, giving $B\le 2h+6$. This proves both thresholds.

## A block version for arbitrary moving stages

The last-stage hypothesis can be removed at the price of less efficient counting. In the [moving interpolation](GILBREATH-SWITCH-RANK.md#proof-by-interpolation-directly-on-changes) let $c_*$ be a stage's pivot column, and $N_*$ count physical blocks of its switches anchored at $c_*$ instead of $i_0$. For any stage with switches, replace its charge $2U_i(0)+4$ there by the smaller of that quantity and
$$
                    (2+1[i_0\not\equiv c_*\pmod B])N_*+4 .           \tag{3}
$$
This holds stage by stage including with the time cutoff of that theorem. It need not assume a $\{1,4\}$ base.

Indeed consider a jump of size $D\ge B$ after $p$ earlier additions on the stage starting at $r$, with current left endpoint $c$. Then $D\mid p$ and $c\equiv c_*\pmod B$. In the notation of the switch proof a switch $m$ enters the jump for some submask $z$ of $p$ and $0\le j<D$ if
$$
             m=c+j+z\quad\text{on the right},\qquad
             m=c-1-j+z\quad\text{on the left}.
$$
Since $D\mid z$, the inclusion test for each $z$ is constant throughout a pivot-aligned $B$-block. The added order is $k=r+p+D+1$ and the shift after reflection is $-m-1+\tau$ with $\tau=D+z$ on the right and $\tau=z$ on the left. Both $\tau$ and the jump order are common to the whole block.

Write $m=c_*+Bn+w$, $i=i_0+Bu+v$, $i_0-c_*=Ba+\eta$ with $0\le w,v,\eta<B$. The low argument $\eta+v-w-1$ has possible carries $-1,0,1$, and only $-1,0$ when $\eta=0$. At each fixed carry the sum over switches in that block of the low tests is independent of the jump, as $k\equiv r+1\bmod B$. The sum over jumps of the high tests is independent of $w,v$ at that carry. Thus each carry contributes at most one dimension per occupied block, with no assumption about cancellations. Small jumps have the existing cost of four. This proves (3).

**OPEN.** No claim forces all winners to merge. The lower bound (1) becomes vacuous for sufficiently large $T$ at fixed panel size. Even many distinct sources can support a single selected route with small loss. The next issue is to combine this required spatial spread with a bound on how long the earlier heights can survive.

## Exact probes

**FINITE-EXACT.** Run `python3 -B gilbreath_switch_blocks.py` here. The [checker](gilbreath_switch_blocks.py) uses every binary word of length 3 through 8, every $2\le q<\text{length}$, and widths 2 and 4. It checks 15,408 final-stage panels including all Newton alignments, the complete-block coefficients, the adjacent vertical relations, and 64,512 moving-stage phases across all pivots, using 23,648 large terms before varying the phase. It also runs 500 seeded sparse cases with dyadic widths 2 through 32, $q$ from 2 through 39 and stage span from 1 through 154. The rank tests use full cyclic periods, including the last-to-first difference, which dominate the rank of any finite panel of that phase.
