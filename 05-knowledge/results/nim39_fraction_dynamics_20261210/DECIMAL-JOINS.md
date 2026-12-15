# Decimal endings on tournament blocks and the cost of four reversible placements

**PROVED.** The four placements of the [marked Ferrers test](../../../research/eight-plane-ferrers-node-count-parity-and-line-bank-index.md) can be implemented by four tournaments on six vertices. Their Hamiltonian path counts are $1,3,19,37$. The product of the counts reads the two relative signs modulo 20 and all three signs modulo 40. In the tournament itself, parity of the number of directed odd cycles **plus the number of intersecting pairs** supplies the missing bit.

Weighting each placement by its actual number of paths destroys relative uniformity. Requiring both the three signs and reversible decimal endings forces at least **60** decorated choices per slot. There are four minimum alphabets. We give the sharp error at every permitted total for integer multiplicities and infinite optimal families of strong tournaments. Allowing a named relabelling changes the optimum again.

## From the old digit trick to one marked slot

The [March digit experiment](../../../04-computation/keys_to_universe.py) used $b,b+1$ as the two extensions of a leading one. The [partial-bit programme](../../../04-computation/ocf_partial_bit_proofs_s116g.py) tracked the carry in $1+2\alpha_1+4\alpha_2+\cdots$. Here a single bit formed from that carry survives forward joins. We use the corrected [THM-466, 2-adic digits of H](../../../01-canon/theorems/THM-466-the-2-adic-digits-of-H-are-odd-cycle-collection-counts.md) and [THM-002, odd-cycle collection formula](../../../01-canon/theorems/THM-002-ocf.md). The historical scripts supply the questions. In particular a path count of nine already confuses $(\alpha_1,\alpha_2)=(2,1)$ and $(4,0)$ on six vertices.

For a tournament $T$ let $H$ count directed Hamiltonian paths, $C$ count directed odd cycles up to cyclic rotation, and $E$ count unordered pairs of distinct such cycles sharing at least one vertex. For odd $h$ prime to five define
$$
 \chi_4(h)=(-1)^{(h-1)/2},\qquad
 \chi_5(h)=\begin{cases}1& h\equiv\pm1\pmod5,\\-1& h\equiv\pm2\pmod5,\end{cases}
 \qquad \chi_8(h)=(-1)^{(h^2-1)/8}.
$$
These signs multiply by inspection of residue classes. The first and last also apply to odd multiples of five. On **every** tournament
$$
                   \chi_4(H)=(-1)^C,\qquad \chi_8(H)=(-1)^{C+E}.       \tag{1}
$$
Indeed $H=1+2C+4\alpha_2\bmod8$ with $\alpha_2=\binom C2-E$. For $H=1+2d$ the exponent of $\chi_8$ is $d(d+1)/2$, hence $C+\binom C2+\alpha_2=C+E\bmod2$. The carry from the single cycles cancels the contribution of disjoint pairs. Each pair of intersecting cycles is counted once even if the intersection is large.

For the actual blocks use vertices $0,\ldots,n-1$ with all edges directed toward the greater index except the reversed pairs shown. The order-one and order-three blocks can be padded on the right by a transitive tail to order six.

| Placement | $H$ | Order | Reversed pairs | $C$ | $E$ | $(\chi_4,\chi_5,\chi_8)$ |
|---|---:|---:|---|---:|---:|---|
| $0$ | 1 | 1 | none | 0 | 0 | $+++$ |
| $e_1$ | 3 | 3 | 02 | 1 | 0 | $---$ |
| $e_2$ | 19 | 6 | 03, 05 | 9 | 36 | $-+-$ |
| $e_3$ | 37 | 6 | 05, 14 | 14 | 89 | $+--$ |

**FINITE-EXACT.** All four orders are least among nonempty tournaments. The maxima through order five are $1,1,3,5,15$. The [checker](decimal_joins.py) computes the small profiles by enumerating cycles and separately counts paths by initial vertex.

Put the blocks in named slot order and direct all edges between blocks forward. Any spanning directed path visits each block contiguously, giving a Cartesian product of internal paths. Every odd cycle lies in a single block. Thus (1) is additive in the exponents. With $c_i$ moves of type $e_i$, the [three primes from the 61-cycle table](DECIMAL-61.md) give
$$
 H=3^{c_1}19^{c_2}37^{c_3},\qquad
 (\chi_4,\chi_5,\chi_8)(H)
 =\big((-1)^{c_1+c_2},(-1)^{c_1+c_3},(-1)^{c_1+c_2+c_3}\big).
$$
The first two exponents have common kernel $\langle111\rangle$. The third flips on the deck mate. This uses the normalized placement convention, with an external orientation bit needed if either lift can be supplied arbitrarily. The [decimal quartet](../decimal_prime_quartet_aliquot_circuit_20261209/README.md) explains the tens-parity distinction between $\chi_4$ and $\chi_5$. The new role of the extra factor two in 40 is (1).

Each fixed context of the other slots gives a permutation of $1,3,9,7$ as the last decimal digit, because its product is a unit modulo ten. The relative sign pair is also locally bijective. These two observations on their own do not give a global map between the two four-element reports. For instance $3^2$ and $19$ both end in nine and give different relative pairs. Exact $H$ recovers the histogram by factorization but forgets slot order. The construction concerns marked words and paths. It makes no assertion about distinct curves on a fixed surface, or the existence of a Collatz map on the tournaments.

## Ten choices and the first failure of uniformity

As a comparison take a three-vertex transitive tournament for zero and a marked triangle for each of three nonzero placements. Keep the label of the triangle. There are exactly $1+3+3+3=10$ ways to choose placement and internal path, hence a ten-letter alphabet with arbitrary per-slot digit labels. If $K$ is the number of moved slots and $r$ the relative output, the enumerator over $n\ge1$ slots is
$$
 \sum_{w:\ r(w)=r} z^{K(w)}
   =\frac{(1+3z)^n+(4\,1_{r=0}-1)(1-z)^n}{4}.                  \tag{2}
$$
Each nontrivial character of the Klein four sums to $-1$ over its three nonzero elements, giving (2) by character inversion. At $z=1$ the uniformity comes from a bijection in any one slot. At $z=3$ the zero report outweighs any particular other report by $(-2)^n$, a signed difference. At twelve slots the counts are $250000003072$ and $249999998976$ for each other report.

There is a second way to test the same failure. Fix the **path count's** ending $3^t\bmod10$, so $K\equiv t\bmod4$. Among undecorated words with this ending the zero report minus any other is
$$
 \frac{(-1)^t2^n+2\cdot 2^{n/2}\cos(n\pi/4+t\pi/2)}4
$$
by taking exponents $t\bmod4$ in $(1-z)^n$. This never vanishes for $n\ge3$. Here the exact path count itself already loses the moved labels. An individual path digit can have ten names without the four path-count endings being distinct.

## Exactly 60 choices at the minimum

Now require the following two properties of four positive integer multiplicities $(a,b,c,d)$ in slot order $0,e_1,e_2,e_3$.

1. Their last digits are the four decimal units, each used once.
2. Their three signs agree with the corresponding row of the first table.

These properties are sufficient for the same fixed-context bijections and signed product decoder. We allow a different assignment of decimal endings to the four named placements. The signs are fixed.

**PROVED.** Taking least positive residues modulo 40, the exact possibilities are
$$
                (a,c)=(1,19)\ \text{or}\ (9,11),\qquad
                (b,d)=(3,37)\ \text{or}\ (27,13).               \tag{3}
$$
Indeed $\chi_4,\chi_8$ specify residues $1,3,3,5\bmod8$ in slot order. Each has two lifts modulo 40 with the required $\chi_5$. Requiring distinct endings within each $\chi_5$ pair gives (3). The actual entries allow arbitrary nonnegative multiples of 40 added separately. Therefore their sum is precisely of the form $60+40k$ with $k\ge0$. The only possible power of ten is **100**, achieved by $(41,27,19,13)$ on six vertices per block with padding. The older [THM-1425, shifted Pascal weights](../../../01-canon/theorems/THM-1425-the-ocf-is-the-weight-two-shifted-pascal-identity.md) discusses a separate 60 as a recurrence period. Here 60 comes from a pair of complementary residue sums, 20 and 40.

For a uniformly chosen decoration define the imbalance by the largest absolute nontrivial Walsh sum, divided by the total for a probability discrepancy. The three raw sums are
$$
       \lambda=(a-b+c-d,\ a-b-c+d,\ a+b-c-d).
$$
All three are nonzero already modulo 40, by the four rows below. This proves a stronger failure. No finite succession of independent such slots, even with arbitrary permutations of the labels, ever gives exact relative uniformity. Every permutation of four points is affine on the binary plane since its affine group has size $4\cdot6=24$. It therefore only permutes and changes signs of the three Fourier entries, which multiply under XOR.

| Total 60 alphabet | Walsh sums | Product of magnitudes |
|---|---|---:|
| $(1,3,19,37)$ | $(-20,16,-52)$ | 16,640 |
| $(1,27,19,13)$ | $(-20,-32,-4)$ | 2,560 |
| $(9,3,11,37)$ | $(-20,32,-36)$ | 23,040 |
| $(9,27,11,13)$ | $(-20,-16,12)$ | 3,840 |

For twelve slots of total 60 each, keeping the same sign decoder gives sharp maximum Fourier error $20^{12}$ in raw counts. The first character forces this value, and the fourth row attains it. With independent **named relabellings** the sharp optimum falls to $2560^4$. The product of the three final magnitudes is at least $2560^{12}$, and cycling the three nonzero labels on the second row once every three slots makes all three magnitudes equal. The resulting exact counts are $544195616212254720000$ for zero and $544195573262581760000$ for each other report. This improvement requires keeping the per-slot permutations. The product alone no longer gives the relative signs by the same fixed character decoder.

## All totals and infinite strong realizations

**PROVED.** Among integer multiplicities of sum $60+40k$, the smallest possible $\|\lambda\|_\infty$ is
$$
              (20,\ 36,\ 28,\ 20)_{k\bmod4},                       \tag{4}
$$
with indexing from zero. For the proof write $a+c=20+40s$, $b+d=40+40t$, $s+t=k$. Then
$$
 \|\lambda\|_\infty=\max\big\{|-20+40(s-t)|,\ |a-c|+|b-d|\big\}.
$$
The first term is 20 at $(s,t)=(\lceil k/2\rceil,\lfloor k/2\rfloor)$ and at least 60 at every other split. For the indicated split the minimum of $|a-c|$ is 2 or 22 as $s$ is even or odd, while that of $|b-d|$ is 14 or 6 as $t$ is even or odd. Indeed each difference starts at one of two values in (3), then changes by $40j$ with $j$ of the specified parity. The minimizing pairs are
$$
 \begin{aligned}
 (a,c)&=40\lfloor s/2\rfloor(1,1)+
     \begin{cases}(9,11)&s\text{ even},\\(41,19)&s\text{ odd},\end{cases}\\
 (b,d)&=40\lfloor t/2\rfloor(1,1)+
     \begin{cases}(27,13)&t\text{ even},\\(43,37)&t\text{ odd}.\end{cases}
 \end{aligned}
$$
Substitution proves (4). The denominator of the normalized error grows while the optimal raw numerator remains bounded.

For tournament path counts, the four phase optima have **simultaneous infinite realizations by strong blocks of the same order**. This requires no assumption about Chan–Pak. Start with the following four minimizing rows.

| $k$ | $(a,b,c,d)$ |
|---:|---|
| 38 | $(401,403,379,397)$ |
| 39 | $(409,403,411,397)$ |
| 40 | $(409,427,411,413)$ |
| 41 | $(441,427,419,413)$ |

**FINITE-EXACT seeds.** The ten distinct numbers in this table have rooted realizations on nine vertices with the same response $B=455$ and with every vertex reachable from the root. The orientations and roots are given in the [checker](decimal_joins.py). For each nonempty subset containing the root, multiply the number of Hamiltonian paths on the subset starting at the root by the path count on its complement, allowing the empty path. Summing gives $B$. The checker uses a subset recursion and verifies reachability.

**PROVED extension.** Apply [THM-5263 (I3), rooted near-join](../../../01-canon/theorems/THM-5263-digit-0-vertices-backward-junctions-sole-exits-and-the-near-join-the-primes-11-13-47-67-are-permanent-near-join-exceptions.md) with $m\ge3$ transitive middle vertices followed by a new last vertex beating only the root. All other edges between parts go forward. The last vertex reaches the whole base via the root and each vertex reaches the last, using a middle vertex if necessary. Each block is now strong of order $10+m$. Every count increases by the same $455\cdot2^m$, a multiple of 40. All three Walsh sums remain unchanged and $k$ increases by $91\cdot2^{m-1}$, a multiple of four. Thus the new blocks still attain (4) exactly. Strength here applies to each choice individually. The forward join across many slots can be reducible. Realizing the minimizers at all other totals is a separate question.

**Reproduction.** Run `python3 -B decimal_joins.py` here. The program enumerates all labelled tournaments on one through five vertices, checks the nine small explicit blocks, the four residue possibilities, every nonnegative lift of total $60+40k$ for $0\le k\le40$, the ten rooted seeds and the twelve-slot cyclic decoration counts. The infinite conclusions follow from the formulas.
