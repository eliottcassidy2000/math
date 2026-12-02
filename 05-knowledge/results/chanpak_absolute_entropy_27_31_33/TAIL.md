# Prescribing a lower Hamiltonian count and the size of its one-arc drop

**PROVED.** A transitive tail can change the two positive terms in the one-arc join formula while preserving its marked endpoint product exactly. The two absolute heights are explicit functions of one nonnegative integer. There is an exact inverse for a prescribed pair of heights within each family. **FINITE-EXACT.** The bank below reaches every odd lower count from 5,271 through 99,999,999 on at most 30 vertices with one physical downward arc reversal in a strong tournament. The drop is at most 120 and equals the product of marked starting-path counts on two disjoint induced subtournaments. The size of the drop may depend on the target. The stronger same-gap count for primes and their septuples is given separately below.

## The two controls

Write $H$ for the number of spanning directed paths, $S_i,E_i$ for the counts starting and ending at $i$, and $Z(D)=\sum_{I\subseteq D}H(I)H(D-I)$ with $H(\varnothing)=1$. Write $R_i$ for the number of ordered covers by two paths in which the distinguished path starts at $i$ and the other may be empty, and $R'_i$ for the ending version. A rooted kernel pair consists of two strong tournaments differing by one arc, with common $H=a$, common $R_p=b$, and $E_p=e-\delta,e$ respectively. The [marked join identity](../chanpak_marked_product_switch_20261202/ONE-ARC.md) joins each kernel toward a rooted board $(W,r)$, except for $r\to p$. Its lower height and drop are
$$aH(W)+bR'_r(W)-eS_r(W),\qquad \delta S_r(W).$$

Take a nonempty tournament $D$, an apex $r$, and $Q=\{i\in D:r\to i\}$. Write $V=D+r$ and let $s=S_r(V)>0$. The following six numbers can be read before any tail is chosen:
$$h=H(D),\ z=Z(D),\ A=\sum_{i\in Q}R_i(D),\ E=\sum_{i\notin Q}E_i(D),\ H(V),\ R'_r(V).$$
Append a transitive tail $1,\ldots,m$ after $D$. For a nonnegative integer $Y$ take $m$ to be its bit length. At tail site $j$ the bit $2^{j-1}$ is set exactly when $j\to r$. Zero gives the empty tail. Let $F(Y)$ sum weights over all earlier zero bits and later one bits. For a pair at distance 1 the weight is 2. At distance $d\ge2$ it is $2^{d-1}$.

The lower and upper counts on the same vertex set are
$$\begin{split}
P(Y)&=P_0+\beta Y+\alpha F(Y)+\gamma(Y\bmod 2),\\
H_{\rm upper}(Y)&=P(Y)+\delta s,\\
P_0&=aH(V)+bR'_r(V)-es,\quad \beta=aA+bz,\quad
\alpha=ah,\quad \gamma=a(h-E).
\end{split}$$
The selected arc lies inside the kernel. The tail does not change its endpoint factor $s$. The [earlier protected binary tail](../chanpak_modular_complete_protected_bridge_20261202/README.md) gave this form of binary arithmetic for an unmarked height. Here the response $R'_r$ is tracked at the same time as $S_r$. For the six-site kernel and a single $D$-site beaten by $r$, the formula specializes exactly to the earlier $37+71Y+23F(Y)+23(Y\bmod2)$.

**Proof.** Starting at $r$ forces a complete path in $D$ before visiting the tail. Choosing its first site in $Q$ gives $s$, independent of $Y$. In a distinguished slot ending at $r$, the predecessor is absent, belongs to $D$, or is a tail site $j\to r$. The first two cases absorb the entire tail at the end of the other slot and give $R'_r(V)$ together. In the third, the two slots split $D$ in $z$ ordered ways, the earlier tail sites in $2^{j-1}$ ways, and the later sites go in the other slot. Hence $R'_r(W)=R'_r(V)+zY$.

For $H(W)$ with a nonempty tail, remove $r$ from a spanning path and consider the paths before and after it. If $r$ starts the path or its predecessor and successor both lie in $D$, the count is $H(V)-E$. If the predecessor lies in $D$ and the successor in the tail, that successor must be the first tail site, and the contribution is $E$ exactly when $r\to1$. If the predecessor is tail site $j$ and the successor belongs to $Q$, the body contributes $A$, by an ordered cover whose second body slot starts at that successor. There are $2^{j-1}$ admissible tail assignments, giving $AY$ in total. In all remaining paths the predecessor is in the tail and the successor is in the tail or absent. All of $D$ lies before $r$. Compress that part, obtaining $h$ times the paths on the tail plus apex that do not start at $r$. The latter number is $1+F(Y)-[r\to1]$: the transitive tail plus apex has $1+F(Y)$ paths by the [weighted inversion formula](../off_apex_binary_tail_unit_bridge_20261202/README.md), and exactly $[r\to1]$ start at the apex. Adding the contributions gives $H(W)=H(V)+AY+hF(Y)+(h-E)(Y\bmod2)$. The identities extend directly to $Y=0$.

For $Y>0$ the last tail site beats $r$, all body sites and all earlier tail sites can reach it, and $r$ reaches all of $D$ along a spanning path counted by $s$. Thus $W$ is strong. At $Y=0$ the construction admits strong $V$ directly. The joins in the bank have nontrivial strong kernels and arcs both ways across the interface, so both joined tournaments are strong.

This also applies to the [two-input endpoint-product constructor](../chanpak_marked_product_switch_20261202/PRODUCT.md). For positive prescribed factors $d,t$, with $d$ even, take its gated board for $V$, $r$ its surviving mark and $D=V-r$. Its invariant $s=(d/2)t$ gives the exact same physical loss $dt$ at every $Y$ when $\delta=2$. Both input tournaments remain induced. There is a second synchronization available: use $(W,r)$ as the *left* kernel attached to either of the proportional right states in [the four-register recursion](ABSOLUTE.md). The new marked start is $sH(B-b)$, independent of $Y$. A further six-site edit then gives a constant gap on each family, with both endpoints and the gap multiplied by seven on the second family.

## An inverse from the requested target and gap

Given $(N,G)$, retain only seeds with $\delta s=G$. For a single seed $0\le F(Y)\le Y$ since the weights contributed by a one bit in position $j$ sum to at most $2^{j-1}$. Thus $Y$ lies in the integer interval
$$\max(0,\lceil (N-P_0-\gamma)/(\beta+\alpha)\rceil)\le Y\le\lfloor(N-P_0)/\beta\rfloor.$$
A shorter inverse is useful for larger targets. For a power of two $B=2^m\ge2$, split $Y=tB+u$ and set $v$ to the reversal of the $m$ bits of $u$ (including leading zeros). Pairs across the boundary contribute $t(B-1-v)$ and one extra for the adjacent pair when the high bit of $u$ is zero and $t$ is odd. Thus
$$N-P(u)=[\beta B+\alpha(B-1-v)]t+\alpha(F(t)+c(t\bmod2)),$$
where $c$ indicates that high bit of $u$ is zero. The parenthesis at the end belongs to $[0,t]$; when $t$ is odd its low one contributes zero to $F(t)$. If $(\beta B)^2>(N-P_0)\alpha$, the interval of possible prefixes has length less than one. Testing the floor of $(N-P(u))/[\beta B+\alpha(B-1-v)]$ suffices for each nonnegative residual. The program chooses the cheaper of these two exact searches and returns actual arc lists. This uses the digit-seam method of the earlier protected inverse with arbitrary rooted coefficients.

## Finite target bank

The kernel census enumerates every strong tournament of orders five through seven up to relabeling, every one-arc reversal with strong result, and every mark. Keep equal $H,R_p$ with increasing $E_p$. Up to the coefficient tuple $(a,b,e,\delta)$ there are 1, 4 and 21 signatures at the three orders. Isomorphic kernel descriptions with the same coefficients give the same two absolute counts. The right-side census uses every rooted tournament $V$ of orders two through eight with $s>0$, including nonstrong $V$ when $Y>0$. The empty tail requires strong $V$. Enumerating $Y$ through $(N_{\max}-P_0)/\beta$ is complete for the stated architecture. Rejection refers to this bank.

| Targets with lower height at most | 1,000,000 | 10,000,000 | 100,000,000 |
|---|---:|---:|---:|
| Odd lower heights with a strong one-arc witness | 499,607 / 500,000 | 4,999,607 / 5,000,000 | 49,999,607 / 50,000,000 |
| Odd primes $p\ne7$ hit | 78,306 / 78,496 | 664,387 / 664,577 | 5,761,263 / 5,761,453 |
| Septuples $7p$ hit, odd prime $p\ne3,7$ | 13,204 / 13,249 | 109,049 / 109,094 | 927,384 / 927,429 |
| Both $p$ and $7p$ hit, among the preceding eligible pairs | 13,058 | 108,903 | 927,238 |
| Both hit with the same positive gap | 12,421 | 106,003 | 905,374 |
| Both hit with gap exactly two | 854 | 7,025 | 60,391 |

At all three ceilings there are 393 missing odd lower heights, the largest being 5,269. The largest missing prime is 4,441 and the largest missing eligible septuple is 3,829. With only the original six-site $(23,24,10,2)$ kernel the million-target numbers for primes, septuples and common-gap pairs fall to 73,218, 12,355 and 1,353, respectively. Kernel diversity changes the attainable absolute counts. The [repository's unrestricted prefix work](../session150_hamiltonian_spectrum_20261103/status/STATUS.md) and [Chan–Pak's Conjecture 6.2](https://www.math.ucla.edu/~pak/papers/DominoPermanent16.pdf#page=17) concern existence at a single height. Here each counted target also has an explicitly constructed strong neighbor of verified larger height.

**Both physical endpoints.** For each balanced kernel, look for an induced vertex set $I$ omitting at least one endpoint of the switched arc and a mark $t\in I$ satisfying $S_t(K[I])=\delta$. Then $K[I]$ is independent of the edit and disjoint from $W$. The identity for this kernel on *every* right input is the product $S_t(K[I])S_r(W)$. Exactly 23 of the 26 coefficient signatures have a kernel admitting such a certificate through order seven; all realizations are tried until a certificate is found or exhausted. This gives a finite menu for the left input. Independent programming of arbitrary positive even left counts uses the gated construction above.

The 23-signature subfamily *still covers the whole interval from 5,271 through 99,999,999*. It reaches 49,999,603 odd targets overall, and 900,672 eligible prime pairs with the same physically marked product value in both switches. The unrestricted 26-signature count in the table is 905,374. The least uniform loss cap for either family on the interval is **120**. All targets have a witness with loss at most 120, while $47{,}163{,}577$ has no witness at a smaller loss in the full bank. One literal recipe there has kernel rows $(78,60,88,112,33,69,18)$, root 6, reversing $\{0,2\}$. The seed is $(142,244,120,114,33,193,17,92)$ with the last site marked and $Y=137$. The marked factors are 2 and 60 and the counts are $47{,}163{,}697\to47{,}163{,}577$. The cap is a minimax statement about these specified families; the minimum over all tournament constructions is open.

The order bound uses the actual tail length. If the right seed has $v$ sites, $z\ge2^{v-1}$ since each subset of the $v-1$ body sites and its complement both have a directed spanning path. A nonempty $m$-site tail has $Y\ge2^{m-1}$. Thus $N\ge b2^{v+m-2}$ and a $k$-site kernel gives at most $k+2+\lfloor\log_2(N/b)\rfloor$ sites. The minimum $b$ at kernel orders five, six and seven is respectively 9, 15 and 33, so all three bounds are at most 30 for the hundred-million ceiling. Bare seeds use at most fifteen sites.

For example the original six-site kernel by itself achieves
$$80{,}673\to80{,}669,\qquad 564{,}687\to564{,}683=7\cdot80{,}669.$$
The seeds (apex last) and tail words are $(6,28,24,1,9),75$ and $(46,60,24,48,33,4),229$. Both marked starts are two, so each edit spends exactly four. Independent subset DP on all four adjacency matrices gives these counts at orders 18 and 20.

## What the entropy measurements lose about this operation

The [conditioned triple measurements](GEOMETRY.md) recover a rooted labeled input up to global converse. Reading one reference arc fixes $S,E,R,R'$ and the join height. Without it, $S$ and $E$ exchange and so do $R$ and $R'$. Even an independently measured gap can fail to resolve this. On the strong rooted tournament with rows $(30,60,40,48,36,1)$ at vertex zero,
$$H=27,\quad S_0=E_0=3,\quad R_0=45,\quad R'_0=27.$$
The board and its converse have identical conditioned readings and their drops are both six. With the same six-site kernel their *literal* height pairs are respectively $1245\to1239$ and $1677\to1671$. In this case the ordinary height, the marked gap and even the full conditioned deck all agree at the input. The orientation of one reference arc supplies the missing starting-height information. For the coarser, unconditioned table even the ordinary height can differ, as in the [27/33 collision](../tournament_entropy_triple_decoder_20261202/README.md).

## Reproduction

Run in this directory with Python 3 and nauty's `gentourng` on the path. The C++ program reads the smaller list of kernel and seed coefficients, groups by actual gap, and counts using the pair-distance definition of $F$. The Python census uses the independent recurrence $F(2v+1)=F(v)$, $F(2v)=F(v)+v+(v\bmod2)$. A target query prints the two tournaments in outgoing-row notation; `--literal` also counts both boards by subset DP when their orders fit available memory.

```sh
python3 -B tail_targets.py --controls
python3 -B tail_targets.py --target 80669 --upper 80673 --two-marks
python3 -B tail_targets.py --order 8 --kernels-through 7 --target 100003 --gap 22
python3 -B tail_targets.py --order 8 --kernels-through 7 --limit 1000000
python3 -B tail_targets.py --order 8 --kernels-through 7 --emit > /tmp/chanpak-tail-bank.txt
c++ -std=c++17 -O3 tail_census.cpp -o /tmp/chanpak-tail-census
/tmp/chanpak-tail-census 100000000 < /tmp/chanpak-tail-bank.txt
python3 -B tail_targets.py --order 8 --kernels-through 7 --two-marks --emit | /tmp/chanpak-tail-census 100000000
```
