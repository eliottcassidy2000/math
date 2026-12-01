# Joint fifty words, remote-edge trades, and weighted aliquot balance

**December 1, 2026.** This continues the [six-number shell](../chanpak_two_contacts_moore_six_digit_shell_20261201/README.md). It neither constructs nor rules out the missing Moore graph. The stronger negative result below concerns the particular cyclic development of the contact incidence, without assuming that development extends to the completed graph.

## 1. Exact progress on the common list

Keep the shell of 10 Petersen vertices and 540 shell sites, with the same gains $(36,37,0,10,9,0)$ over $\mathbb Z/54$. For each pair of fibre indices $i<j$, let $D_{ij}$ be its four distinct old route shifts. Fifty length-ten words, normalized to have coordinate 0 zero, would supply all remote contacts by simultaneous development. Their differences in columns $i,j$ must use each element of $\mathbb Z/54\setminus D_{ij}$ once. The word normalization is without loss *within this development model*. It makes each other column a permutation of a prescribed 50-element list; the remaining pair checks constrain how those permutations line up.

Two actual certificates are in the replay:

* **All ten columns jointly modulo 3.** Ten representative words, each rotated five times by the cyclic permutation of the underlying Petersen labels and renormalized, give fifty rows. On every one of the 45 pairs and each residue $r\bmod3$, the tally is exactly $18-\#\{d\in D_{ij}:d\equiv r\}$. An integer search over orbits furnished this solution, but acceptance uses only exact counts. In this search a single orbit variable contributes five rows to all pair tallies simultaneously. This extends the previous binary certificate, not by assuming its rows lift.
* **The first three columns exactly modulo 54.** A fifty-row numerical list passes the undiminished quotas on $(0,1),(0,2),(1,2)$. This checks a genuinely coupled triple at the full modulus, not just three marginal histograms. A swap search constructed it and the replay checks it without trusting the score or a solver.

The separate mod-2 and mod-3 lists do not prove a joint mod-6 list, because the row pairing would have to be chosen consistently for all coordinate pairs. A bounded attempt to lift the ten ternary orbit seeds to mod 6 with the same rotation did not produce a solution and gives no infeasibility claim. The full mod-54 ten-column list remains open in this session.

## 2. Exact remote-edge compiler

Suppose the full list of contacts is found. Define $w(x)$ as the ten-coordinate word of remote vertex $x$, after development. Any two distinct such words agree in at most one coordinate, by the pair counts: agreeing in two would give the same pair difference and the same translate. Let $B$ denote the existing shell-to-shell matching adjacency and $X$ the shell-by-remote incidence.

For each remote $x$ and each fibre $i$, there are exactly **seven occupied targets**: its own contact $w_i(x)$ and the shell neighbors in fibre $i$ of its six contacts in the fibres linked to $i$. Those seven are distinct. If one coincided with the own contact, the two contacts of $x$ would be linked in the shell; if two others coincided, its two contacts would share a shell neighbor. Both are forbidden by the pair table. The **47 other slots** must be covered by going first to a remote neighbor $y$ and then to the specified shell site.

This gives a precise wiring problem:
1. An admissible edge $xy$ is one for which all ten contacts of $y$ lie in the unoccupied targets of $x$, and conversely. It covers 20 slots, ten at each end.
2. Select edges so that each of the $2700\cdot 10\cdot47=1,269,000$ slots is covered exactly once. In particular each vertex has 47 remote neighbors and there are 63,450 remote edges.
3. For pairs of remote vertices, no length-one edge or length-two remote route may repeat a route already supplied by a common shell contact, nor may two chosen remote routes coincide. These are forbidden triangles and squares on the remote endpoints, with shell contacts included.

These conditions are sufficient: every pair of vertices then has at most one route of length one or two, and the full graph is 57-regular on $57^2+1$ sites, so its radius-two counts are saturated. The route slots in step 2 are equivalently the matrix identity $XC=J-(B+I)X$ for the remote adjacency $C$. The verifier tests the slot and collision conditions and runs a known positive control: in Hoffman–Singleton, a pentagon, its 25-site shell and the four remote pentagons pass the same formulation with two residual slots per fibre. It does not pretend to instantiate the missing degree-57 words or edges.

## 3. The cyclic incidence forces at least 7,490 asymmetric remote edges

First an exact trade lemma. For two completions with the same shell and incidence, let a remote vertex $x$ lose $t$ neighbors and gain $t$ others when passing between their remote graphs. The per-coordinate multisets of the removed and inserted neighbors are equal by the slot equation. Each removed neighbor therefore needs a matching inserted word in each of ten coordinates. These ten words must be different: two distinct remote words agree at most once. **Every changed remote row trades at least ten neighbors.**

Now let $\sigma$ be the half-turn (simultaneous addition of 27) on shell and remote words, fixing the Petersen. It preserves the entire supplied incidence and shell by the cyclic ansatz. It is not assumed to preserve the remote graph. Apply the trade lemma to $C$ and $\sigma C\sigma^{-1}$. Call a remote vertex *good* when its row is identical in both graphs; otherwise it is *bad*. This split is invariant under the half-turn, so both counts are even.

* Every good vertex is adjacent to its half-turn mate. Otherwise the two have a unique common neighbor, necessarily remote (their shell contacts differ in every fibre). Goodness of both would send that neighbor to a second one, since the half-turn is fixed-point-free on the remote words.
* A good pair cannot have any edges to another pair which is internally adjacent. An edge would bring its reflected edge; together with the two internal pair edges these form a square. In particular, after counting its one mate edge every good vertex sends all **46** remaining remote edges to bad vertices.
* Each bad vertex has at least ten present edges absent from the conjugated graph by the trade lemma. Such an edge cannot touch a good vertex. Thus a bad vertex can receive at most **37** of the good-to-bad edges.

Writing $g+b=2700$, we have $46g\le37b$, so $b\ge1497$, and evenness strengthens this to $b\ge1498$. There are at least $10b/2\ge\mathbf{7490}$ present remote edges whose reflected edge is absent. Equivalently the symmetric difference with the reflected edge set has size at least 14,980. This is a local trade-and-routing reason why **a nearly unchanged reflection is not enough**; it does not follow merely by quoting the global exclusion of involutions [in Ishida's preprint](https://arxiv.org/html/2606.29183v2).

## 4. Weighted aliquot defect: what survives the change of measurement?

Use the repo's [divisor-count conventions](../supersingular_divisor_shapes_qseries_20261022.md): $F$ counts $1<d<n$ dividing $n$, $S$ counts its squarefree members, $U$ its prime members. Thus $F-S-U$ compares nonsquarefree proper divisors with proper prime divisors; see the [Fano shear on $p^2qr$](../source_sink_fano_seven_divisors_20261201/README.md). To make this a genuinely aliquot-type sum, keep the two types but weight by $d^t$:
$$G_t(n)=\sum_{\substack{1<d<n,\ d\mid n\\d\ \mathrm{nonsquarefree}}} d^t-\sum_{\substack{p<n,\ p\mid n\\p\ \mathrm{prime}}}p^t,\qquad t\ge0.$$
Then $G_0=F-S-U$. The following completely classifies the zeros for $t>0$.

* Every prime gives zero, with both sums empty. Squarefree composites and prime squares have strictly negative defect.
* Other than the form $p^2q$ for distinct primes, every nonsquarefree composite not already listed has strictly **positive** defect. Choose a repeated prime $p$. Match its prime summand to $p^2$ and each other prime $r$ to $p^2r$. All targets are distinct, nonsquarefree, proper and strictly larger; the only failures of properness are the two exceptional shapes $p^2,p^2q$.
* On $p^2q$, the formula is $G_t=p^{2t}-p^t-q^t$. If $q\ge p^2$ it is negative. If $q<p^2$ there is exactly one positive real zero, since $p^{-t}+(q/p^2)^t$ strictly decreases from 2 to 0. This zero is above 1 exactly when $p^2-p<q<p^2$. There is **no positive integer zero**, since $p^{2t}=p^t+q^t$ would imply $p\mid q^t$.

Thus the balanced shapes $p^3,p^2qr$ from counting have positive weighted excess for every $t>0$, not just for the ordinary sum. The positive integer weighted balances are **exactly the primes**. This is the useful analogy with the remote list: after a total count balances, a comparison retaining the actual labels can still break it.

There is a concrete link to the [first-25-prime square-sum rails](../gamma99_first25_prime_detours_20261201/README.md). For $p,q$ both in that list, the windows $p^2-p<q<p^2$ pick out exactly $(2,3),(3,7),(5,23),(7,43),(7,47)$. Three of these are precisely the rails from 2 whose square root is itself prime: $2+7=3^2$, $2+23=5^2$, $2+47=7^2$. In general a rail $2+q=p^2$ with prime $p>2$ lands in the required window because $q=p^2-2$. The fourth rail $2+79=9^2$ fails that prime-root condition, while 43 illustrates that the wider inequality need not be a square-sum rail. This relationship uses the actual arithmetic of the labels, not their positions in the list.
