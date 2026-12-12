# Which interlaced planes give denominator nine its advantage?

Write $F_2(x)=Q((x-2)/9)$ and $F_3(x)=Q((x-14)/27)$. An unoriented plane is a set of four distinct binary words with XOR zero. It passes when its four images also XOR to zero. A plane separates if a cut puts one of its nonzero directions entirely below the cut and another entirely above. Write $D$ for the number of passing planes interlaced on both sides (*neither* side separates), $I,O$ for those separating only in input or output, and $B$ for those separating on both sides. All counts here are of actual planes. The unrestricted ordered-triple numerator at width $h$ is $3N^2-2N+24(D+I+O+B)$, $N=2^h$. [Earlier sublinear bound on $I+O+B$ after normalization](INTERLACED-PLANES.md) · [Unrestricted comparison](RATIONAL-SECTION.md#optimizing-the-last-increment-and-comparing-a-27-denominator-rival)

## An exact tensor of the input and output cuts

**PROVED** for every binary prefix-tree isometry, at every width. On a passing plane the three nonzero directions have valuations $j,j,t$ with $j<t$, and the distinguished pairing of vertices sharing a $t$-bit prefix is the same on both sides. Fix its raw direction $d$ of valuation $t$. The unordered edge $\{x,x\oplus d\}$ contributes a record
$$
             (i,s,R,P),\qquad i=x\bmod2^t,\quad
             s=F(x)\oplus F(x\oplus d).
$$
Here $R$ is the unordered pair of raw high words obtained by discarding $t$ low bits, and $P$ its corresponding output pair. The two high words in each pair have opposite parity, so their even member identifies the pair given $d,s$. Two records give a passing plane with this distinguished direction precisely when they share $s$ and have different $i$. Two such records give an input rectangle at *some* cut precisely when their $R$ labels agree; the corresponding output test compares $P$.

Indeed, if input low and high directions separate, the pure high direction has strictly highest valuation and hence is $d$. The low direction must have length at most $t$, so the two high endpoint sets above bit $t$ agree. Conversely, if the sets agree, matching identical high words produces a pure low direction $i\oplus i'$, with first separating cut its bit length. The same reasoning applies to the image since a dyadic isometry preserves all labeled pair valuations.

For any list of labels write $H(L)=\sum_\ell\binom{n_\ell}{2}$ for unordered same-label record pairs. For fixed $d$ the four observable totals are
$$
 T=H(s)-H(i,s),\quad X=H(s,R),\quad Y=H(s,P),\quad B=H(s,R,P).
$$
An equal $R$ pair cannot repeat $i$, since those two coordinates specify the entire raw edge. An equal $P$ pair cannot repeat $i$ by the output analogue and injectivity of the low prefix map. Thus $(D,I,O,B)=(T-X-Y+B, X-B,Y-B,B)$ is a disjoint positive tensor. Summing over $d$ counts each passing plane exactly once.

To recover **both first cuts**, cap them by $u,v$. In the equality test for $R$ also require $i\mathbin{\rm div}2^u=i'\mathbin{\rm div}2^u$. In the $P$ test make the same comparison with the low output prefixes and $v$. First differences in both caps give the joint histogram, including infinite first-cut times by subtraction from the marginals. An independent arithmetic-section formula evaluates the both-rectangle block for Collatz codes. Its three width-eight totals and both width-19 rival totals agree with this edge census. [Arithmetic overlap formula](TWO-SIDED-SECTION-COLLISIONS.md) The implementation here uses $O(N)$ memory and scans $O(N^2)$ edges per cap pair, with expected constant-time hashing for the joint coincidences. The raw and output marginal bins are accessed directly. No list of passing planes is needed. [Counter with optional cut caps](interlaced_census.cpp)

Already at width three the identity and the triangular affine permutation with table $(2,1,0,3,6,5,4,7)$ have the same total of 14 passing planes and the same two marginal rectangle counts of ten each. Their $(D,I,O,B)$ are $(4,0,0,10)$ and $(2,2,2,8)$. Directly enumerate the 14 planes in the three-dimensional binary space. At width two the only plane separates on both sides, making three the first failure of determination by these three marginal totals. The obstruction occurs within the actual Collatz affine sections at width four. The shifts $Q(x)$ and $Q(x+2)$ both have 52 passing planes, with 40 input and 40 output rectangles; their $(D,I,O,B)$ are $(8,4,4,36)$ and $(4,8,8,32)$ respectively. [Direct replay](interlaced_gates.py)

## What one more bit does to each block

**PROVED.** At fixed $t\le h-2$, $D_{h,t}\ge B_{h,t}$. Choose the edge of the distinguished pairing with smaller low residue and toggle the raw top bit at each endpoint of that edge. The output top bits toggle at exactly the same endpoints. This is an involution preserving success, $d$ and $s$; both $R$ and $P$ of that one record toggle their top-bit representative. For a both-rectangle this breaks both coincidences. At $t=h-2$ there are only two possible representatives on each side. Thus the involution exchanges the two entire blocks and $D_{h,h-2}=B_{h,h-2}$. At $t=h-1$ every plane separates on both sides; this block has $\binom{2^{h-1}}2$ planes, independently of the map.

A second identity gives the flow *between widths*. Write the new output top bit as the raw top bit plus a Boolean function of the lower address. A nondegenerate passing lower plane $L$ lifts to eight passing upper planes if the four values of this function sum to zero, and to no passing planes otherwise. Call the former lower plane live. A side already interlaced stays interlaced under every lift. For a lower side which separates, its pure low direction is unique. It remains low precisely when its two lifted endpoint bits agree. For raw lifts these are two of the four new bits, subject only to the single raw XOR equation. For output lifts the same equality has an offset determined by the two lower addresses.

Therefore every live double-interlaced plane sends eight lifts to $D$, and every live one-side-only plane sends four lifts to $D$. If both lower sides separate, two linear conditions control their persistence. If the conditions have distinct directions they are independent and there are two doubly interlaced lifts and two both-rectangular lifts. If the directions coincide, the conditions agree or disagree, giving four lifts of each kind or zero of each kind respectively. Planes degenerating at the lower width have the new top-bit direction; all $\binom{2^h}{2}$ belong to $B$. In particular
$$
  D_{h+1}-B_{h+1}+\binom{2^h}{2}
     =4\!\sum_{L\ {\rm live}}
        (\mathbf1_{L\ {\rm input\ interlaced}}+\mathbf1_{L\ {\rm output\ interlaced}}).
$$
This exposes the missing measurement in an iteration on the four counts alone: survival of the next test on each lower plane, as well as its low-direction top-bit relation if the separate counts $D,B$ are required.

## Which shells swing the full count?

**FINITE-EXACT.** For the two rational sections the unrestricted lead comes increasingly from double interlacing on the following complete boards. The percentage is $24(D_2-D_3)/(C_2-C_3)$, where $C_i$ is the unrestricted ordered-triple numerator.

| Width | $D_2$ | $D_3$ | Portion of the full lead |
|---:|---:|---:|---:|
| 7 | 5,660 | 5,860 | −192.31% |
| 8 | 33,528 | 32,564 | 35.34% |
| 9 | 185,880 | 173,948 | 59.83% |
| 10 | 976,860 | 900,644 | 68.46% |
| 11 | 4,910,108 | 4,513,044 | 73.34% |
| 12 | 23,817,396 | 21,984,756 | 76.71% |
| 13 | 112,540,960 | 104,604,244 | 79.63% |
| 14 | 520,880,208 | 487,257,092 | 82.21% |
| 15 | 2,374,156,136 | 2,231,992,316 | 84.50% |
| 16 | 10,686,216,172 | 10,085,644,844 | 86.40% |
| 17 | 47,586,704,512 | 45,079,641,660 | 87.87% |
| 18 | 209,932,715,212 | 199,644,427,576 | 88.93% |
| 19 | 918,632,401,476 | 877,131,672,196 | 89.63% |

At width 16, among doubly interlaced planes alone, $F_2$ wins at exactly the four maximal valuations $t=2,3,4,5$. These supply 1,974,051,704 extra unoriented planes. The $t=1$ deficit is 991,721,672, the aggregate deficit at $t=6$ through 14 is 381,758,704, and $t=15$ is tied. The net doubly interlaced advantage is 600,571,328. At each subsequent complete width 17, 18 and 19, the same four valuations give all the strictly positive differences. All other nonterminal shells favor the rival. On the full four-block tensor the differences in order $(D,I,O,B)$ are
$$
                (600571328,\ 14630844,\ -30273996,\ 110220856).
$$
The corresponding unrestricted raw difference is 16,683,576,768. At width seven the cumulative lead survives a *negative* doubly interlaced difference. The all-width sign of the unrestricted difference remains open.

**PROVED all-width obstruction at $t=1$.** Whenever the maximal valuation is one, the four raw corners cover all four residues modulo four. For $F_2$ no such plane passes at any width $h\ge3$. Indeed $(x-2)/9$ reduces to $x-2$ modulo eight, an XOR-affine permutation there. The native $Q_3$ flips its high bit over just the residue $1\bmod4$. Thus the four corners give an odd top-bit error. In the same shell $F_3$ contains the doubly interlaced six-bit seed $\{2,40,29,55\}$ with images $\{28,14,25,11\}$ in the indicated order. All four high sections equal $Q(x+1)$. Double interlacing is hereditary, so its contribution to the $F_3$ shell at every width $H\ge6$ is exactly $24E_{H-6}(Q(x+1))/4^6$ from this seed alone. It is at least $24(H-4)/4^6$ for $H\ge8$ by the universal dyadic energy bound. Thus the rival's advantage in this shell already has positive linear lower growth; the finite sign changes cannot be dismissed as a bounded loss. [Simultaneously equal arithmetic tails](CUBIC-SECTION-TRANSFER.md) · [Universal bound](RANDOM-TREE.md)

Compile and run from this directory. Widths through eight automatically compare every block in every maximal-valuation shell to a separate enumeration of all unordered quadruples.

```sh
c++ -O3 -std=c++17 -pthread interlaced_census.cpp -o /tmp/interlaced-census
/tmp/interlaced-census 2 17 --shells
/tmp/interlaced-census 18 19 --section 9 --threads 3 --shells
/tmp/interlaced-census 18 19 --section 27 --threads 3 --shells
/tmp/interlaced-census 2 8 --caps 2 1
```

## Opposite linear contributions exist in every maximal-valuation shell

**PROVED with a finite periodic certificate.** For *every* $t\ge2$ and either choice of winner $F_s$, $s=9,27$, there are two low $t$-bit raw residues $i,j$ such that the rival has **zero** passing planes in this entire residue-pair block at every width $H\ge t+2$. Here the high-valuation edge at each residue has valuation exactly $t$. The winner has, in the same block, doubly interlaced passing planes of normalized ordered mass at least
$$
                \frac{24(H-t-3)}{4^{t+5}},\qquad H\ge t+7 .
$$
The favorable residues differ when the winner switches. This holds even at the four valuations carrying the positive aggregate observed through width 19. It does not determine the sign after all residue pairs are summed.

**The two-bit obstruction.** Within raw residue $i$ the upper map of any dyadic isometry at its next two bits is XOR-affine; its linear part sends $(x_0,x_1)$ to $(x_0,x_1+g_i x_0)$. The gate $g_i$ is bit $t+1$ of $F(i)\oplus F(i+2^t)$. The common high direction at a shell-$t$ edge has odd low bit, so its two output differences disagree at bit $t+1$ whenever $g_i\ne g_j$. No precision above that bit can restore a pass.

For a positive cylinder, take a passing doubly interlaced seed of width $r$ whose four remaining affine sections are identical. The entire cylinder contributes $24E_{H-r}(F_{\rm tail})/4^r$, since the upper raw quartet ranges freely over all XOR-zero tuples, and interlacing persists. By the universal energy bound it is at least $24(H-r+2)/4^r$ for $H-r\ge2$. It suffices to give such a seed by $r\le t+5$ satisfying the rival's unequal-gate test. The pairs for the four smallest valuations are as follows. Each of the eight seeds in the certificate has common tail $Q(x+1)$.

| $t$ | $i,j$ for winner nine | $i,j$ for winner 27 |
|---:|---:|---:|
| 2 | 0,2 | 0,1 |
| 3 | 7,2 | 0,4 |
| 4 | 12,2 | 2,10 |
| 5 | 10,2 | 26,6 |

**The periodic construction.** Fix winner $s$ with center $z$ and rival $s'$ with center $z'$. Restrict raw addresses to $z+2^k X$, with $0\le z<2^k$. The winner has zero low parity word and suffix $Q(X/s)$. At the rival start $(z-z')/s'$, let $m$ be the number of odd steps through time $k$ and $b=T^k((z-z')/s')$. The rival suffix is $Q(3^m X/s'+b)$. Choose a suffix seed of maximal valuation $q$, giving full valuation $t=k+q$. Raw and winning-output interlacing shift up by $k$ bits. A rival suffix gate mismatch kills the entire pair of full raw residues $z+2^k i,z+2^k j\pmod{2^t}$.

Only three fixed suffix seeds are needed per orientation. Rows list the seed width, valuation, and four raw words; the distinguished edges are the first two and last two entries. Within each row the winning suffix has one common arithmetic state at all four endpoints, as checked by the fixed parity-word recursion. The seed width exceeds $q$ by at most five.

| Winner | Width | $q$ | Four suffix words |
|---:|---:|---:|---|
| 9 | 7 | 3 | 58,114,16,88 |
| 9 | 9 | 4 | 251,331,168,280 |
| 9 | 9 | 4 | 234,282,221,301 |
| 27 | 10 | 5 | 481,641,351,575 |
| 27 | 7 | 2 | 49,109,7,91 |
| 27 | 8 | 3 | 114,122,97,105 |

For winner nine the rival starts at $-4/9$ and visits $-2/9,-1/9,1/3,1,2,1$. For winner 27 the rival starts at $4/3$ and visits $2/3,1/3,1,2,1$. In both cases from $k=4$ onward $b$ is periodic of period two, and $m$ increases by one per two steps. The gate uses only the rival suffix modulo $2^{q+2}\le128$. Since $3^{32}\equiv1\bmod128$, the gate for each listed seed is periodic in $k$ with period dividing 64 after $k=4$. For every $t\ge9$, all six choices have $k=t-q\ge4$ and $2^k>z$. Thus widths $t=9,\ldots,72$ cover one complete period. Check $6,7,8$ separately, omitting a seed when its $k$ is too short. At each of these 67 tested valuations at least one of the three candidates has unequal rival gates. Equivalently, encoding $t=6$ in bit zero, the following masks have bitwise union $2^{67}-1$ in each row.

| Winner | First seed | Second seed | Third seed |
|---:|---|---|---|
| 9 | `77777777777777777` | `532cd32cd32cd32cf` | `6f906f906f906f906` |
| 27 | `6fe2efe2efe2efe28` | `55555555555555555` | `3c3c3c3c3c3c3c3c2` |

This completes the quantified all-width construction. Run `python3 -B interlaced_gates.py` in this directory to check all six periodic seeds, the eight small seeds, their common tail coefficients, and all gate masks. [Certificate and verifier](interlaced_gates.py)

### The same opposed raw blocks carry quadratic one-error discrepancies

**PROVED.** Count exactly one wrong output bit on the same raw XOR-zero tuples in a gate block. Multiply its probability by $2^H$, as for the unrestricted energy. In the losing section the gate mismatch forces output bit $t+1$ (bit zero is least significant) to be wrong. Exactly one error therefore forces the *entire* syndrome to be $2^{t+1}$. In a repeated affine section the full normalized count at this fixed singleton syndrome is constant at every $H\ge t+2$, by the odd-weight fair-bit theorem. This bounds the contribution of the entire constrained block by a constant depending on $t$.

In the winning section the four low outputs of the synchronized width-$r$ seed XOR to zero. Each of its 24 orderings admits exactly the single-error count of its common suffix $F_{\rm tail}$. The contribution, with full-board normalization, is
$$
           \frac{24}{4^r} L_{H-r}(F_{\rm tail}),\qquad
           L_j(F)=2^j\Pr(\operatorname{wt}(D_j(F))=1).
$$
Repairing any of the four named output corners changes only an upper bit here. The repaired output plane and the raw plane still contain the original interlaced lower pattern. Thus the contribution survives restriction to interlacing on both sides, with any named repair. The [positive smoothing inequality](INTERLACED-ONE-ERROR.md) and the lower bound $\liminf E_j(F_{\rm tail})/j\ge3$ for these rational affine tails yield
$$
 \liminf_{H\to\infty} \frac{\text{winning normalized one-error mass in the block}}{H^2}
           \ge \frac{36}{4^r} \ge \frac{36}{4^{t+5}}.
$$
This is an opposite quadratic ordering on different raw residue pairs within *every* fixed $t\ge2$. [Frozen single-syndrome counts](RATIONAL-DOMINANCE-TENSOR.md#odd-weight-output-errors-have-a-constant-normalized-count-in-the-native-problem) · [Rational-tail lower bound](RATIONAL-DOMINANCE.md)

The cut tensor also loses information before any limit. On $h\ge2$ raw bits, translation by $2^{h-2}$ acts only on the top two bits and is XOR-affine: in that pair it flips the lower bit and adds its former value to the higher. It preserves every direction valuation and every first separating cut. For cuts $r\le h-2$ it merely relabels the high words bijectively. At cut $h-1$ a plane separates precisely if it contains the top-bit direction, which the shear fixes. Thus $F(x)$ and $F(x+2^{h-2})$ have identical complete cut tensors at $h$ and all lower widths, including the shell and both cut caps. For $h=4$, $Q(x)$ and $Q(x+4)$ both give 1,984 raw successes. At width five they give respectively 10,688 and 11,456, and their exactly-one-error counts are respectively 10,560 and 9,792 among the $32^3$ raw tuples. Even all the joint cut counts at those earlier widths leave the next test undetermined within the affine Collatz family.
