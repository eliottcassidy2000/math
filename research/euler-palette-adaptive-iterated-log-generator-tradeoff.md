# Each additional exact palette query replaces a logarithm by an iterated logarithm

In the [adaptive partition oracle](https://github.com/eliottcassidy2000/math/commit/b014f00032bcf6e06dd892a2d8b87ff522f40694), a query has cap \(B\) in companion-block units. Its zero branch is free and its positive response labels are partitions priced by weight. For every fixed query depth \(t\ge1\), the number of ordinary candidates distinguishable at that cap obeys
\[
 C_1(B)\sim \frac{B}{a(\log B)^2},\qquad
 C_t(B)\sim\frac{B}{4a(\log^{(t)} B)^2}\quad(t\ge2),
 \qquad a=\frac{3}{2\pi^2}.
\]
Here \(\log^{(t)}\) denotes the \(t\)-fold iterated natural logarithm (the statements are for \(B\to\infty\) at fixed \(t\)). For a pool of \(N\) types the corresponding smallest cap is \(a N(\log N)^2(1+o(1))\) at depth one and \(4aN(\log^{(t)}N)^2(1+o(1))\) at fixed depth \(t\ge2\). A bounded number of exceptional classes does not change these leading terms.

**Greedy inversion.** Let \(W_j\) be the sum of the \(j\) cheapest positive partition weights. The [Hardy–Ramanujan inversion](https://github.com/eliottcassidy2000/math/commit/f87fc1df4339b6b6f298ff5e177be8f80e045b1e) gives \(W_j\sim a j(\log j)^2\). If each response can carry \(C\) candidates at the next layer, then the \(C\)-fold repeated list buys \(k=Cj+O(C)\) positive slots, where \(j\) is the last complete level with \(C W_j\le B\): only the next partition's copies can be partially used. Whenever \(B/C\to\infty\), monotone inversion therefore gives
\[
 k\sim\frac{B}{a(\log(B/C))^2}.
\]
Indeed \(j\sim (B/C)/(a(\log(B/C))^2)\), so \(O(C)=o(k)\). For \(C_0=1\), this proves the first-depth formula with the free baseline. For later fixed depths the previous formula gives \(B/C_{t-1}\to\infty\) and \(\log(B/C_{t-1})\sim 2\log^{(t)}B\). Also \(C_{t-1}=o(k)\), since \(\log^{(t-1)}B\) grows faster than \(\log^{(t)}B\). Hence \(C_t=C_{t-1}+k\) has the asserted asymptotic. Monotonicity and substitution invert the cap, since the slowly varying iterated logarithm agrees asymptotically for \(N\) and \(N(\log^{(t)}N)^2\).

**Exceptional tags.** For any fixed number \(f\) of exceptional types with a nontrivial repetition discount, reserve \(O_f(1)\) cap at the first query. Assign them distinct fixed physical partitions (e.g. one part of distinct small positive sizes); their repeated codes are distinct. Forbid those finitely many positive slots for ordinary types in that first query. It costs at most \(fC_{t-1}\) ordinary slots relative to the unrestricted greedy list, by removing them from an optimal allocation; ordinary branches then use the ordinary decision tree. This loss is \(o(C_t)\) for every fixed \(t\), including \(t=1\) where \(C_0=1\). The trivial upper bound by discarding exceptional types matches. In the quartic/quintic setting the underlying supply of irreducibles is ample at these caps for large \(p\): each queried partition weight is at most \(B\), whereas each palette orbit supplies \(\gg(p^3)\) distinct irreducibles and the relevant caps are \(O(p^2(\log p)^2)\) or smaller. Multiplication by eight or ten converts blocks to named generators. In particular the quintic depth-two cap in generators is \((12/\pi^2+o(1))p^2(\log\log p)^2\), versus \((12/\pi^2+o(1))p^2(\log p)^2\) at depth one.

The improvement comes from reusing each partition label for a whole downstream decision tree. Neither numerical precision nor samples needed to obtain exact probabilities are included.
