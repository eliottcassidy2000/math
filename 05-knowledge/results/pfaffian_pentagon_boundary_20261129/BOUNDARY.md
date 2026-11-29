# A twelve-vertex interpretation of 1,025 and an exact Borel–Cantelli boundary

**PROVED.** In one labeled twelve-vertex signed Pfaffian profile there are exactly twelve transitive tournaments. Fix the arc between the first and last sites of the original order. Reversing that same arc takes two of the twelve from one Hamiltonian path to **1,025**, and leaves ten at one. All twelve land in the same new signed profile. The 1,024 paths gained in the first two examples encode the 1,024 rooted switching classes on six vertices. The twelve-site switching entropy is 55, one of the four positive triangular Fibonacci numbers.

## The path and the switching kernel

Use the full vector of signed perfect-matching terms, with labels and their order fixed. For even \(n\ge4\) put \(e=\binom n2\) and \(c(n)=\binom{n-1}{2}\). Two tournaments have equal term lists precisely when their sign difference, in binary notation, has the form
\[
 x_{ij}=s_i+s_j+k,\qquad \sum_i s_i+(n/2)k=0\pmod2 .
\]
Indeed any four distinct sites support three pairings, each extendible by the same matching outside. Equality of all term signs forces the three pair sums on those sites to agree. Fix an anchor. Removing its edge bits by switching leaves every anchor edge zero and all other edge bits the same, since they agree on every leaf triangle. Undoing the gauge gives the displayed form. Conversely the sum on every matching is exactly the displayed parity. Simultaneous negation of all spins changes no edge and preserves the parity, so the kernel has \(2^{n-1}\) elements. Hence there are \(2^{c(n)}\) equally likely term lists for uniform independent arc signs. The same number counts ordinary labeled switching classes. Their fibers can be different. [Earlier six-vertex calculation](../tournament_11_plus_4_petersen_pfaffian_20261129/README.md)

A tournament with one Hamiltonian path is transitive, for any directed triangle already contributes to the [odd-cycle packing expansion](https://arxiv.org/abs/2307.05569). Start from \(1<\cdots<n\). Switching this order gives another transitive order precisely when its binary spin word has at most one change. Otherwise an alternating subsequence \(010\) or \(101\) makes a directed triangle. The allowable switches are the \(n\) prefix cuts of lengths \(0,\ldots,n-1\), modulo complementary cuts. They give the circular rotations. Taking the converse preserves transitivity. The rotations and reversed rotations are disjoint: switching preserves all triple sign products and converse negates them. To stay in the same term profile, rotation \(j\) and converse bit \(k\) must satisfy \(j+(n/2)k=0\bmod2\). For \(4\mid n\) the even rotations and their converses survive. For \(n=2\bmod4\) exactly one direction survives at every rotation. Therefore exactly \(n\) transitive tournaments occur in every profile containing one, and exactly \((n-1)!\) profiles contain one.

Reversing an arc of span \(g>1\) in a transitive order leaves the increasing path and adds \(2^{g-1}\) paths. Each subset of its \(g-1\) interior sites goes, in increasing order, before the reversed arc, and its complement after. The exterior sites are ordered padding. For \(g=1\) the new order is still transitive. This is the repo's [one-back-arc construction](../chanpak_birth_atlas_metagraph_20261117/root/PROOF.md). At \(n=12\) the original endpoints have span eleven in the original order and its converse. They have span one in the other ten permitted rotations. Flipping the same labeled arc multiplies the same Pfaffian terms in every case, proving the assertion about the destination profile. Label the ten interior sites by the edges of \(K_5\). The subset gives ten independent leaf arc bits, precisely the normalized positive-root-spoke representatives of the six-vertex switching classes. This bijection retains the specified labeling.

Thus \(H=105^2-100^2=1+2^{10}=1025=5^2\cdot41\). The factor 41 is one of the four Monster primes missing from the Baby Monster. In addition \(\operatorname{ord}_{41}(2)=20\), since \(2^{10}=-1\) and \(2^4\ne1\bmod41\). In the decimal family \((10^a+5)^2-10^{2a}-1=10^{a+1}+24\), \(a=2\) is the only nonnegative integer yielding a power of two. For \(a\ge3\) its 2-adic valuation is exactly three and the value exceeds eight. The first two values are 34 and 124. More generally a span \(2^r+1\) realizes every Fermat number \(1+2^{2^r}\) by one arc flip, independently of primality.

The positive triangular Fibonacci numbers are \(1,3,21,55\) by Luo Ming's classification. Their triangular indices \(1,2,6,10\) give tournament orders \(3,4,8,12\) at which the switching entropy \(c(n)\) is Fibonacci. The order-three statement uses ordinary switching. The other three also have a full signed matching profile. Every \(2^{c(n)}+1\) for \(n\ge4\) is composite: the triangular exponent \(c(n)>1\) has an odd divisor greater than one, since the odd one of its two consecutive factors can equal one only in the first triangular number. [Luo Ming, Theorems 1–2](https://fq.math.ca/Scanned/27-2/ming.pdf) · [Earlier arithmetic comparison](../primegame_blocks_register_decomposition_metagraphs_20261031.md)

There are 105 unordered pairs of six-site Pfaffian terms and 105 single terms on eight sites. The first action of \(S_6\) has orbits of sizes 45 and 60, distinguished by whether the matchings share an arc or form an alternating hexagon. The second, fixing both added vertices, has orbits of sizes 15 and 90, distinguished by whether those two vertices are paired together. Hence the cardinal equality gives no \(S_6\)-equivariant bijection. In particular \(105^2\) counts ordered pairs of eight-site terms, while the path identity uses its arithmetic difference from 10,000.

## The profile remembers which seams balance their changes

**PROVED.** Call \(\{u,v\}\) coherent if the signs \(a_{uz}a_{vz}\) are constant for all \(z\ne u,v\). The two sites then compare either identically to every outsider or oppositely to every outsider. The property is unchanged by a cut or by converse, hence is determined by a Pfaffian profile. For its fiber \(F\), let \(F^e\) be its image after physically reversing the labeled arc \(e=uv\), and let \(\tau=(uv)\) permute labels. Then
\[
                     \tau F=F^e\quad\Longleftrightarrow\quad e
                     \text{ is coherent}.
\]
Indeed \(T\) and \(\tau(T^e)\) differ only at \(uz,vz\), at both precisely when \(a_{uz}a_{vz}=-1\). For their difference to have kernel form, the equal differences at \(uz,vz\) force \(s_u=s_v\), and the unchanged \(uv\) forces \(k=0\). All exterior spins must then agree. Constant exterior comparisons suffice, as the difference is zero or the even cut on \(\{u,v\}\). A relabeling permutes whole fibers (including the fixed sign convention on the terms), proving the equivalence. On a coherent seam the involution \(T\mapsto\tau(T^e)\) of \(F\) pairs the increments \(H(T^e)-H(T)\) with their negatives. This gives the entire symmetry of the one-arc response histogram by a physical relabeling.

The established name for coherent pairs is *CR-associated vertices*, meaning covertices or revertices. Zeng, You, Zhao and Lai prove their switching invariance and call a tournament with none *basic*. The term-level relabeling criterion above connects their invariant with physical arc-flip increments. [Zeng, You, Zhao and Lai, §2–4](https://arxiv.org/abs/2508.07332)

**Classification.** The graph of coherent pairs is a disjoint union of paths and isolated sites, unless it consists of a single spanning cycle. A spanning cycle occurs exactly for profiles containing a transitive tournament. To see the degree bound, put \(q(u,v,z)=a_{uv}a_{vz}a_{zu}\). For fixed coherent \(uv\) this quantity is a sign independent of \(z\). Around \(u\), the signs for any two coherent neighbors \(v,w\) are opposite, since \(q(u,v,w)=-q(u,w,v)\); so there are at most two such neighbors. A proper cycle is impossible: switch a site outside it to a source. Consecutive sites of the cycle now have equal comparisons with that source and hence everywhere outside their pair. Deleting any one site \(w\) of the cycle leaves a connected path; its members all compare the same way with \(w\). Thus every site of the cycle would be a source or sink within it, impossible on at least three sites.

If the cycle is spanning, normalize one site to a source. Consecutive sites of the remaining path compare identically to all outsiders. On each consecutive triple all three arcs thus follow its listed order or its reverse, and these directions agree on overlaps. Repeated twin comparisons give that order on the entire path. This is a transitive representative. If the switch used was odd, rotating its transitive order by a one-site prefix switches it once more, giving a transitive representative of the original signed profile. Conversely in a transitive order, a pair compares equally to outside sites and oppositely to sites between its ends; it is coherent precisely when one of those two sets is empty. The coherent graph is therefore precisely the undirected circular order, including its first-to-last seam. This recovers the circle from the full term list without specifying where to cut it into a linear Hamilton path.

The tournaments detected by the spanning cycle are the classical local orders. Equivalently they avoid both four-site diamonds, a directed triangle with a common source or common sink. Thus a four-site principal substructure can already obstruct the entire circular fiber. [Babai and Cameron, Lemma 3.3](https://doi.org/10.37236/1516)

## The alternating clique sends the circular fibers to the 11+4 fibers

**PROVED.** On \(2m\ge6\) sites let \(F\) be a signed profile containing a transitive order. Color its coherent circle alternately black and white. Reverse every arc within the black sites. Reversing every arc within the white sites gives exactly the same resulting signed profile \(G\), since every perfect matching uses the same number of black-black pairs as white-white pairs. This gives a label-equivariant bijection from the \((2m-1)!\) such \(F\) onto a single orbit of profiles \(G\). Every \(G\) has zero coherent pairs, and the maximum possible number of four-site diamonds through a pair of sites reconstructs the original circle. For \(2m=6\), the image is **exactly the profiles with eleven terms of one sign and four of the other**.

In the standard transitive order \(0,1,\ldots,2m-1\), flip pairs of even sites. Denote the Pfaffian by \(P_m\). Subtract row 2 from row 0 and column 2 from column 0 (zero-based labels). The new row 0 has entries 2 at site 1 and \(-1\) at site 2, and otherwise vanishes. Its first Pfaffian minor is \(P_{m-1}\). In the second minor the leading odd sites 1 and 3 have equal comparisons with the other sites, so their unit entry factors out and leaves \(P_{m-2}\). Thus
\[
 P_0=P_1=1,\qquad P_m=2P_{m-1}+P_{m-2}
  =\frac{(1+\sqrt2)^m+(1-\sqrt2)^m}{2}\quad(m\ge2).
\]
Changing the order of labels only changes the global Pfaffian sign. At orders 2 through 12 the absolute values are \(1,3,7,17,41,99\). These half Pell–Lucas numbers arise from the alternating coloring; the transfer eigenvalue here is the silver ratio.

For any four sites in circular order, substitute their two colors into \(a_{12}a_{34}-a_{13}a_{24}+a_{14}a_{23}\), using the normalized signs of the flipped transitive representative. Its absolute value is 3 exactly for an alternating color word, and is 1 otherwise. Absolute principal Pfaffians are invariant under the full-profile kernel. For a pair of same-color sites at distance \(t\) in their own color's cycle, choose the other two sites from opposite arcs between them. The number of containing diamonds is \(t(m-t)\). For an opposite-color pair at clockwise distance \(2s+1\), a completing pair lies entirely on one of the two arcs, in the order required for alternation. The count is
\[
 \binom{s+1}{2}+\binom{m-s}{2}=\binom m2-s(m-1-s).
\]
For \(m\ge3\), \(t(m-t)\le m^2/4<\binom m2\). The opposite-color count reaches \(\binom m2\) exactly at \(s=0,m-1\), which are the circle edges. This reconstruction is intrinsic to \(G\); applying its alternating-clique flip recovers \(F\). Every pair belongs to a diamond, which has no coherent pair. Hence \(G\) has none. At six sites, taking complements of the diamond four-sets also recovers exactly the six circle edges: the alternating four-sets are precisely the complements of adjacent sites. The [finite replay](profile_boundary.py) counts exactly 120 profiles of absolute Pfaffian seven among all 1,024; injectivity and \(5!=120\) give surjectivity. On fifteen terms, absolute sum seven is precisely an 11+4 split. Here the two cardinalities count positive and negative matching terms. The [earlier 11+4 coordinates](../tournament_11_plus_4_petersen_pfaffian_20261129/README.md) count invariant and free arc bits.

**FINITE-EXACT.** The orbit description reduces the Hamiltonian counts of all 3,840 six-site tournaments in the 11+4 sector to one fiber of size 32. Its path counts and multiplicities are
\[
 \begin{array}{c|rrrr}
 H&13&17&31&45\\\hline
 \#&12&6&12&2
 \end{array}
\]
in every one of its 120 profiles. The replay forms the canonical alternating-clique representative, enumerates its kernel, and counts its directed Hamiltonian paths by the vertex-subset recurrence. The initial physical clique flip takes the increasing order from one path to thirteen. Joining the result to the four-site alternating-clique tournament, a diamond with three paths and absolute Pfaffian three, gives examples
\[
       (|\operatorname{Pf}|,H)=(7,13),\qquad (21,39).
\]
For an ordered join every Hamiltonian path traverses its two blocks in order. For even-sized blocks the Pfaffian also multiplies: expand the exterior power of the joined skew form. Its cross term is a decomposable two-form with one leg in each block, so its square vanishes; its linear term cannot fill the top degree of two even-dimensional blocks. These examples distinguish exact Chan–Pak path gaps from the same integers realized as Pfaffians.

## All moments and the quotient by coherent paths

**PROVED.** Let \(X\) count coherent pairs of a uniform labeled tournament on \(n\ge3\) sites. The entire distribution is determined by
\[
 \mathbb E\binom Xr =
 \frac{n!}{(n-r)!}\binom{n-1}{r}
 2^{r+\binom{n-r}{2}-\binom n2}\quad(0\le r<n),
 \qquad \mathbb E\binom Xn=(n-1)!2^{-\binom{n-1}{2}}.
\]
In particular, among the 1,024 six-site signed profiles, 304 have zero coherent pairs, 240 have two adjacent pairs, 360 have two disjoint pairs, and 120 have a circular order.

For the proof, prescribe an undirected linear forest on all sites with \(r\) edges, \(k=n-r\) path components (including isolated sites) and \(a\) nonsingleton components. On the event that each prescribed pair is coherent, the parity of the switches at its two endpoints that makes them compare identically to all outsiders is determined. The forest makes all these parity prescriptions consistent. Once normalized, each nonsingleton path is transitive in its prescribed order or in reverse. All comparisons between different components are uniform. This gives \(2^{\binom k2+a}\) normalized tournaments, and there are \(2^r\) distinct choices of the parities just removed. Thus the probability of containing the forest is \(2^{r+\binom k2+a-\binom n2}\). For \(r>0\) there are
\[
 \frac{n!}{(k-a)!a!2^a}\binom{r-1}{a-1}
\]
such labeled forests. Place the ordered sites into \(k-a\) singleton positions and \(a\) paths, allocating at least one extra site to every path. Divide by permutations of paths of each kind and reversal of each nonsingleton path. Every proper edge subset of a coherent graph is a linear forest, by the classification above. Summing over \(a\) and using \(\sum_a\binom ka\binom{r-1}{a-1}=\binom{n-1}r\) proves the first formula. For \(r=n\) only a spanning cycle qualifies. A transitive order and its \(n\) prefix rotations represent one ordinary switching class, giving the stated probability at odd orders as well. Binomial inversion gives \(\Pr(X=j)=\sum_{r\ge j}(-1)^{r-j}\binom rj\mathbb E\binom Xr\).

**The possible numbers of coherent pairs** at every \(n\ge4\) are exactly
\[
           \{n\}\ \cup\ \{n-k:4\le k\le n,\ k\ne5\}.
\]
Indeed normalize all path components to blocks, as above, and contract them to a quotient tournament \(Q\). A quotient with only one or two blocks gives a transitive normalized order and hence the spanning cycle. For three or more blocks, a coherent quotient pair lifts to a coherent pair joining the blocks. If block \(U\) beats block \(V\), and they compare equally with every outside block, take the last site of \(U\) and the first of \(V\) in their transitive orders. If their outside comparisons are opposite, take the first of \(U\) and the last of \(V\). Both cases contradict maximality of the components. Thus \(Q\) has no coherent pair. Conversely replace each site of any such quotient with a nonempty transitive block. No cross-block pair can be coherent because its comparisons with other whole blocks already obstruct it. Within each block precisely consecutive sites are coherent, since every outside block compares identically with the entire block. This realizes each block-size vector with \(X=n-|Q|\).

The moment formula gives probabilities \(0,1/4,0,19/64,85/256\) of zero coherent pairs at orders \(3,4,5,6,7\), respectively. For every \(k\ge8\), \(\mathbb E X=\binom k2/2^{k-3}<1\), so a quotient of that size exists. Thus four and all sizes from six onward occur. The path partition is intrinsic. Its normalization leaves only whole-block switches, which act as ordinary switching on the quotient. No block orientations or multiplicities are needed to identify its switching class.

The same forest count gives an exact weighted enumeration by quotient. For \(4\le k\le n\), the mass of tournaments on \(n\) with a stipulated relabeling- and switching-invariant collection of basic \(k\)-site quotients equals
\[
  \frac{n!}{k!}\binom{n-1}{k-1}\,
       2^{n-k+\binom k2-\binom n2}\times
       \Pr(\text{a uniform }k\text{-site tournament belongs to the collection}).
\]
Sum the forest count for \(r=n-k\), retaining just the specified normalized quotients. Basicity ensures that each retained forest is the full graph of coherent pairs, counted once. For example, all four-site basic quotients are diamonds. By the known determinant classification, the maximum absolute principal Pfaffian is exactly three precisely for their switched transitive blowups. For every \(n\ge4\) this happens with probability
\[
    \frac{n!}{4!}\binom{n-1}{3}\,2^{n-\binom n2}.
\]
It is equivalent to \(X=n-4\). The classification of local orders gives the corresponding probability \((n-1)!2^{-\binom{n-1}2}\) for maximum one. An invariant behind both counts is that two surviving consecutive vertices of the same transitive block have identical external comparisons. Subtract one of their skew-adjacency rows from the other and apply the same column operation. Pfaffian expansion deletes both up to sign. Thus the absolute principal Pfaffian on any even subset is the corresponding quotient Pfaffian on precisely its odd-multiplicity blocks. [Determinant classification, Zeng et al.](https://arxiv.org/abs/2508.07332)

**Hamiltonian enumeration after normalization.** Let \(A\) be the adjacency matrix of such a quotient \(Q\), and let \(Q[\mathbf m]\) replace site \(i\) by \(m_i\) transitive sites, deleting it for \(m_i=0\). Taking the empty path count to be one, the labeled-site exponential generating function is
\[
 \sum_{\mathbf m\ge0}H(Q[\mathbf m])\prod_i\frac{x_i^{m_i}}{m_i!}
   =1+\mathbf1^\mathsf T D(I-AD)^{-1}\mathbf1,
 \qquad D_{ii}=e^{x_i}-1,\quad D_{ij}=0\ (i\ne j).
\]
Collapse each maximal same-block run of a path. Consecutive blocks now follow arcs of \(Q\). If block \(i\) occurs in \(h\) runs, distributing its sites among the ordered nonempty runs contributes \(h!\,{m_i\brace h}\), since their internal order is forced. Its exponential generating function is \((e^{x_i}-1)^h\). Summing the quotient walks yields the matrix series. This formula counts paths of the normalized representative. Recovering the count before an arbitrary switching requires the deleted spin bits. For a single growing block, with \(d\) fixed outside sites, its run count is at most \(d+1\); for positive block sizes the path-count sequence is consequently an integer linear combination of \(j^m\), \(1\le j\le d+1\). This yields an exact recurrence rather than an independence approximation.

**The formula also counts every physically switched representative and both ends of any arc flip.** Retain the spin word on each normalized transitive block. Split its displayed order into maximal consecutive runs of equal spin. Comparisons within a run remain transitive. Comparisons between two runs are uniform, both inside an original block and across blocks: start with their normalized direction and reverse it exactly when the two run spins differ. Include the global converse bit if prescribed by the fiber. The resulting tournament is exactly a transitive blowup of this explicit run quotient, so the same matrix coefficient gives its physical path count. To flip a labeled arc, refine the runs at its endpoints until both endpoints are singleton blocks, and reverse their arc in the run quotient. The old and new matrix coefficients then give the exact ordered change with the same multiplicity vector. This grammar screens arbitrary arc targets; the size of the run quotient may grow with the original order, and coverage of every target requires a separate existence argument.

## Recurrence in overlapping windows

**PROVED.** Take countably many ordered vertices with independent fair directions on each pair. At start \(j\) inspect vertices \(j,\ldots,j+n_j-1\), for any nondecreasing even orders \(n_j\ge4\). Prescribe a feasible signed Pfaffian profile on each window's local labels. One may retain any subset of that profile, including an exact Hamiltonian count or those tournaments for which a specified labeled arc flip gives a prescribed pair of counts. Write \(b_j\) for the retained number and \(p_j=b_j2^{-\binom{n_j}{2}}\). Almost surely hits occur infinitely often if and only if \(\sum_jp_j=\infty\). In that case their number by start \(N\), divided by \(\sum_{j\le N}p_j\), tends to one. For an unthinned profile \(p_j=2^{-c(n_j)}\).

Put \(t(r)=\max(0,\binom r2-r)\). On a proper overlap of \(r\) sites, the kernel restricts onto all patterns \(s_u+s_v+k\). A spin at one outside site can enforce the global parity. The restriction has dimension \(\min(r,\binom r2)\), including \(r=0,1,2\). For \(r\ge3\) the cut space has dimension \(r-1\) and the constant-one signing is independent of it, as a triangle detects. Given the complete earlier tournament, the probability of the later full profile is either zero or \(2^{-c(n_j)+t(r)}\): divide the \(2^{n_j-1-\min(r,\binom r2)}\) compatible kernel elements by the number of free assignments outside the overlap. Thinning can only decrease the conditional bound.

For earlier start \(i\) there are at most \(n_i-1\) later overlapping windows. Since \(r\le n_i-1\) and \(c(n_i)-t(n_i-1)=n_i-1\), every such conditional probability is at most \(2^{1-n_i}\). Let \(S_N\) count hits and \(\mu_N=\sum_{j\le N}p_j\). Disjoint windows are independent, giving
\[
 \operatorname{Var}(S_N)
 \le\sum_{i\le N}p_i[1+2(n_i-1)2^{1-n_i}]\le 2\mu_N .
\]
Apply Chebyshev and Borel–Cantelli at the first indices where \(\mu_N\) crosses \(k^2\). The ratios of adjacent square thresholds tend to one, and both counts and means are monotone. Summable means give only finitely many hits by the first Borel–Cantelli lemma. For example, using \(\lfloor 2^{c(n)}n^{-\beta}\rfloor\) starts at each even order yields infinitely many unthinned hits exactly when \(\beta\le1\).

**A second threshold concerns missed orders.** For each even \(n\), prescribe any nonempty retained subset of one profile, with probability \(p=p_n\). In a fresh disjoint stretch of the same infinite tournament take \(M=\lfloor(\log n+b\log\log n)/p\rfloor\) consecutive starts. Then
\[
 \Pr(\text{all }M\text{ starts miss})\sim\frac{1}{n(\log n)^b}
\]
for fixed real \(b\) as \(n\to\infty\), using natural logs. Consequently almost surely only finitely many stages miss if \(b>1\), and infinitely many miss if \(b\le1\).

For the estimate, divide the starts into blocks with \(L=\lfloor p^{-1/2}\rfloor\) retained starts and \(n-1\) omitted between successive retained blocks. Omit the final partial block. The retained blocks use disjoint vertex sets. In each, Bonferroni and the overlap estimate give hit probability \(u=Lp[1+O(Lp+n2^{1-n})]\), uniformly in the chosen subset. The omitted starts have total expected hits \(O(Mpn/L+(L+n)p)\). Since \(p\le2^{-c(n)}\), this is smaller than every inverse power of \(n\). With \(K=\lfloor M/(L+n-1)\rfloor\), we have \(Ku=Mp+o(1)\) and \(Ku^2=o(1)\). Thus \((1-u)^K=\exp(-Mp+o(1))\). Restoring omitted starts changes the miss probability by less than every inverse power. Disjoint stages are independent, so both Borel–Cantelli directions apply to their misses. These estimates apply to nonempty target fibers. Nonemptiness for arbitrary admissible odd counts remains the Chan–Pak question.

The same two recurrence laws apply to the event that **some** profile containing a transitive tournament occurs, with single-window probability \(p(n)=(n-1)!\,2^{-c(n)}\). This event is exactly the ordinary switching class of the *set* of transitive tournaments. Its members form one orbit under switching and vertex permutations, at all orders. Restriction to any \(r\) sites maps onto the corresponding family there with equal fiber sizes: relabelings and cuts on the \(r\) sites extend to the whole set. For \(r=0,1\) put \(p(r)=1\). For \(r\ge2\) the same formula for \(p(r)\) follows from the \(r\) prefix rotations and \(2^{r-1}\) cuts. Conditional on any fixed earlier complete window, the later probability is therefore zero or \(p(n_j)/p(r)\). As \(p(k)\) is nonincreasing and \(r<n_i\), this is at most \((n_i-1)2^{2-n_i}\). The variance argument gives an absolute constant times \(\mu_N\), and the block estimate has error term \(O(n^2 2^{-n})\) in place of \(O(n2^{-n})\). Thus the coverage law persists even after forgetting which of \((n-1)!\) signed profiles occurred.

## Where PPVW leave the endpoint

In the Park–Poonen–Voight–Wood alternating-matrix model the rank-\(\ge r\) probability at height \(H\) has exponent \(-(r-1)/24+o(1)\), with \(H^{20/24+o(1)}\) elliptic curves up to that height. The shell exponent \((21-r)/24\) gives convergence above 21, and their model gives many hits below. At **exactly 21**, Theorem 7.3.3 supplies a subpower upper count, and its proof explicitly allows either convergence or divergence. For a family growing like \(H^{1/d}\) the formal boundary is \(r=1+24/d\). If its population is asymptotic to \(cH^{1/d}\) and individual probabilities are comparable to \(H^{-1/d}(\log H)^{-b}\) at exact equality, shell \([2^k,2^{k+1})\) has expected mass comparable to \(k^{-b}\). The convergent Borel–Cantelli implication needs no independence. Divergence requires an additional hypothesis, such as the overlap control above for tournaments. [PPVW, Theorem 7.3.3 and §8.3](https://math.mit.edu/~poonen/papers/bounded-ranks.pdf)

Run the [finite replay](profile_boundary.py) with Python 3 in this directory.
