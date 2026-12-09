# Chan–Pak by cycle completion: exact strong-order counts and the circle law

**FINITE-EXACT:** every odd height from 23 through 73 has a strong witness. The full strong-order sets and the counts of labelled completions of a fixed directed ring are computed, without choosing any representative witnesses. **PROVED:** an all-size circle law for the expected odd-cycle packing polynomial, and a rotation constraint on the individual height coefficients. **OPEN:** positive height coefficients for all larger targets.

The new calculation builds on the [odd-cycle/Camion order analysis written concurrently](../chanpak_odd_cycle_order_spectrum_20261209.md), the [two graded packing axes](../cycle_simplex_axes_20261206/README.md), the [Moore pentagon completion warning](../moore_chanpak_pentagon_packing_20261128/README.md), and the [physical unit forks](../chanpak_dyadic_unit_forks_and_three_run_capacity_20261209.md). It preserves the multiplicity of completions at each absolute height, rather than just one witness or a congruence. The inherited one-hub limitation and the prime-family reduction are not rederived.

## 1. The actual object and its size

By [Grinberg–Stanley](https://arxiv.org/abs/2307.05569),
\[
H(T)=\sum_{\mathcal P}2^{|\mathcal P|},
\]
where \(\mathcal P\) runs over all vertex-disjoint collections of simple directed odd cycles of length at least three. The empty packing contributes one. Two overlapping odd cycles contribute separately, but not as a two-cycle packing. A lone \(C_{2r+1}\) is a degree-two Moore graph of diameter \(r\); it is the **underlying graph of a counting unit**, not the degree or diameter of the completed tournament. In particular a strong even-order tournament still has odd cycles, yet cannot have an odd *spanning* cycle.

Pin the forward directed ring \(0\to1\to\cdots\to n-1\to0\) and let \(R_n(h)\) be the number of orientations of all remaining chords for which \(H=h\). For \(n\ge3\),
\[
 R_n(h)>0 \quad\Longleftrightarrow\quad
 \text{some strong tournament of order }n\text{ has }H=h.
\]
The forward implication is immediate; the reverse uses [Camion's Hamiltonian-cycle theorem](https://www.numdam.org/item/ASENS_1964_3_81_3_267_0/), then relabels along a Hamiltonian cycle. We need **both** parities of \(n\).

For comparison with an unrestricted labelled count, write \(C(T)\) for the number of directed Hamiltonian cycles modulo cyclic rotation. Counting pairs of a tournament at height \(h\) and one of its spanning directed cycles in two ways gives
\[
 (n-1)!\,R_n(h)=\sum_{T:H(T)=h} C(T).
\]
Also \(nC(T)\le H(T)\): cutting a cycle at a marked edge produces a path, and its missing closing arc and cyclic order are uniquely recoverable. Thus the positive dependence of the ring count on \(C(T)\) is an explicit weighting, and it preserves existence.

For given \(h\), [Busch's strong minimum](https://doi.org/10.37236/1141) bounds the sizes by \(n\le1+3\log_5 h\), or more sharply by the exact three-class floor. Arbitrarily large ordinary witnesses, once a single one exists, can be made by singleton padding; that operation does not keep the whole tournament strong. It also adds no directed odd cycle. In an ordinary tournament, nontrivial strongly connected components multiply the \(H\)-values and add their orders, as in the concurrent order note.

## 2. The exact absolute-height transform

Let each free chord have a sign \(x_e\) positive when its lower label beats its higher label. A candidate ordering \(\pi=(v_1,\ldots,v_n)\) contributes its path indicator
\[
 2^{-(n-1)}\prod_{i=1}^{n-1}(1+\epsilon_i),
\]
where \(\epsilon_i\) is \(+1\) if its \(i\)-th step has the desired direction and \(-1\) otherwise. For fixed ring arcs it is a constant, and for a chord it is either \(x_e\) or \(-x_e\). Expanding and summing over all \(\pi\), every selected path run of odd length cancels: reverse just the selected block inside the ordering. This is an involution, retains the chosen underlying edges and their chord monomial, and changes sign by \((-1)^{\rm length}\). If several runs have odd length pick the first of them in the ordered list of runs; the run positions stay the same. This pairing works even when some of the run's edges are pinned.

For a fixed unordered even-path forest \(F\) with \(c\) paths and \(s\) edges, there are \(2^c(n-s)!\) compatible ordered embeddings, with a common sign for the forest product. Its coefficient can therefore also be recorded by forest rather than ordering. In either implementation, group by the **free** chord subset, keeping the signed contribution of the ring edges. A single exact Walsh–Hadamard evaluation then gives the values on the whole chord cube at once. The denominator is \(2^{n-1}\), and the transform is over integers. Finally histogram by **absolute** \(H\), not by \(H\) modulo an auxiliary modulus.

### Size-resolved census (strong orders)

| Possible strong orders | Odd heights \(23\le h\le73\) with exactly those orders |
|---|---|
| 6 | 23 |
| 7 | 35, 39, 47, 55, 67 |
| 8 | 63 |
| 6, 7 | 25, 27, 29, 31, 33, 37, 41, 43 |
| 6, 7, 8 | 45 |
| 7, 8 | 49, 51, 53, 57, 59, 61, 65, 69, 71, 73 |

The [replay](replay.js) evaluates the fixed-ring cubes at all orders 3–8. The cube dimensions at 6, 7, 8 are 9, 14, 20, the support cardinalities 13, 67, 297. Orders at most 5 top out at 15; Busch's \(f(9)=75\) and monotonicity exclude all \(n\ge9\) in the displayed range. Selected labelled completion coefficients:

| \(h\) | \(R_6(h)\) | \(R_7(h)\) | \(R_8(h)\) |
|---:|---:|---:|---:|
| 23 | 36 | 0 | 0 |
| 45 | 20 | 49 | 40 |
| 47 | 0 | 14 | 0 |
| 63 | 0 | 0 | 16 |
| 65 | 0 | 280 | 24 |
| 67 | 0 | 147 | 0 |

In particular the neighboring odd heights 63 and 67 need different strong sizes, and 23 and 63 would both be lost in an odd-*spanning*-ring-only proof. At order 7 the spectrum straddles 63 but misses it, which is a hostile check for any intermediate-value argument based only on the chord cube's connectivity.

Run **node replay.js --all** to print all three histograms, the smaller controls, and exact first and second moment checks. The implementation records coefficients using per-ordering even-run masks, not witness graphs or Hamiltonian-path subset DP.

### Rotation divisibility

Cyclic relabelling of the pinned ring acts on the completions and preserves \(h\). A completion fixed by a subgroup of order \(b\mid n\) has a free action of that subgroup on its Hamiltonian paths: a vertex permutation fixing an ordered spanning path fixes every vertex. Hence \(b\mid h\). Every orbit of completions at height \(h\) has size \(n/b\), so
\[
 \frac n{\gcd(n,h)} \mid R_n(h).
\]
For prime \(n\), reduction mod \(n\) counts exactly the fixed circulant completions and can only see \(h\) divisible by \(n\). This is an exact restriction on the *multiplicities*, not a claim that the allowed heights occur.

## 3. An all-order ring law retaining the two packing axes

For a packing let \(c\) be the number of cycles and \(s\) the number of uncovered vertices, and write \(G_T(u,v)=\sum u^c v^s\). Let \(\mathbb E_{\rm ring}\) denote the mean over uniform independent chord directions. Define
\[
 B(x,y)=\exp\left(vy+\frac{u x}{2}+
          u\sum_{\substack{\ell\ge3\\\ell\ {\rm odd}}}
             \frac{(x+y)^\ell}{\ell\,2^\ell}\right).
\]
Then \(\mathbb E_{\rm ring}G_T\) is the sum of the following contributions over subsets \(F\) of pinned edges:
* From the empty set, \(n![y^n]B\).
* From any proper nonempty subset whose \(k\) maximal runs are all even and have \(2j\) edges total, put \(t=n-2j-k\). Its contribution is
  \[
       2^{k-2j} k!t![x^k y^t]B.
  \]
* All other subsets contribute zero. There are
  \[
       \frac nk\binom{j-1}{k-1}\binom{n-2j-1}{k-1}
  \]
  subsets of type \((j,k)\): choose the ordered positive half-lengths and ordered positive gaps, place a starting vertex, and divide by the \(k\) choices of first run.

**Proof.** In an ordered orientation of a directed cycle on \(\ell\) specified edges, each unpinned edge has probability \(1/2\); a pinned edge with requested orientation sign \(\epsilon\) contributes \((1+\epsilon)/2\). Expand the product on the pinned edges so the \(F\)-term demands only the selected edges, with their signs. On any proper \(F\), reversing an odd-length run inside its packed cycle flips this sign and preserves all other selected edges. Importantly, signs on unselected edges do not constrain this term. For the full ring there is no compatible odd packing when \(n\) is even, and when \(n\) is odd its two directed cycles have opposite signs and cancel.

If every selected run is even, contract each to a heavy vertex \(x\); other vertices are light \(y\). A heavy vertex has an odd number of original vertices, as does a light vertex, so any cyclic component is odd after expansion precisely when the contracted cycle is odd. At least three contracted vertices give the usual directed-cycle factor \(u(x+y)^\ell/(\ell 2^\ell)\). A singleton heavy vertex can close its run into one odd directed cycle, giving \(ux/2\); a singleton light vertex is unused and gives \(vy\). The \(k\) heavy paths have two orientations each and \(2j\) marked edges already assigned factors \(1/2\), giving \(2^{k-2j}\). This collects the weighted expectation, not independent choices of actual packing coefficients on a single oriented board.

For \(H=G_T(2,1)\), the exponential simplifies to \((1+(x+y)/2)/(1-(x+y)/2)\). Thus
\[
 \frac{\mathbb E_{\rm ring}H}{n!/2^{n-1}}
 =1+\sum_{\substack{1\le j,\ 2j<n\\1\le k\le \min(j,n-2j)}}
 \frac nk\binom{j-1}{k-1}\binom{n-2j-1}{k-1}
 \frac{2^k(n-2j)!}{n!}
 =1+\frac2{n-1}+O(n^{-2}).
\]
The first correction is the \(n\) adjacent edge pairs. For the remainder, pairing consecutive edges within each even run injects the \(2j\)-edge subsets into choices of \(j\) adjacent edge pairs. Bound their count by \(\binom n j\) and \(2^k\le2^j\). The resulting \(j\)-term is bounded by \(2^j n!^{-1}\binom n j(n-2j)!\), at most \((4/n)^j/j!\) for \(j\le n/4\) and at most \(2^j/(j!)^2\) beyond. If only the corresponding forward spanning path is pinned, precisely the subsets containing the closing edge are lost. Rotation counts that share as \(2j/n\), so the extra relative mean caused by the closing edge is exactly \(4/[n(n-1)]+O(n^{-3})\) asymptotically.

**Next positivity test.** The order interval is finite at every \(h\), and the remaining arithmetic target can use the two prime lanes of the concurrent order analysis. Proving a positive \(R_n(h)\) for at least one admissible \(n\) in each lane would give a nonconstructive proof at that target. The circle law controls the first moment and the two packing axes, but it cannot by itself supply that positive coefficient. Mean control can coexist with internal gaps, as the same fixed-ring census demonstrates. The correct object for a Fourier or positivity argument is the absolute-height distribution, not merely the cyclic inventory, the mean, or the availability of a unit fork in each residue.
