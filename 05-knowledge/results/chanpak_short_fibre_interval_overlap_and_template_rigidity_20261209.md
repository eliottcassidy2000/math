# Fixed-short Chan–Pak intervals: two genuine overlaps and a finite-template barrier

This extends the [fixed-short cycle-size fibers](chanpak_odd_cycle_size_fibres_20261209/README.md), the [odd Moore-cycle packing ledger](chanpak_strong_orders_odd_moore_packing_20261209.md), and the [dyadic fork capacity bound](chanpak_dyadic_unit_forks_and_three_run_capacity_20261209.md). The new theorem is a negative result about a large recursive architecture, not a negative result about Chan–Pak. The finite certificates show the desired interval overlap is real.

## 1. Overlap in actual adjacent orders

Use [the positive odd-cycle packing formula](https://arxiv.org/abs/2307.05569). At order \(n\), odd cycles of length \(\ge n-2\) hit every other odd cycle, so contribute only \(2\) each. The short ledger keeps cycle lengths and pack types below that cutoff, not only a single total. Fix the directed Hamiltonian cycle \(0\to1\to\cdots\to n-1\to0\); use lexicographic free-pair bits starting low, with 1 meaning reverse from increasing orientation.

For \(n=8,9\), write the short profile as \((c_3,c_5,d_{33},d_{35},d_{333})\), with \(d\)'s unordered pack counts. At order seven the short profile is just \((c_3,d_{33})\).

| order | short profile | every odd count in | masks, in increasing count order |
|---:|:---|:---|:---|
|7| \(12,8\) | 131–143 | 196,1253,1766,739,962,746,4841 |
|8| \(11,29,4,1,0\) | 129–131 | 541184,533025 |
|9| \(9,19,6,3,0\) | 129–131 | 58720257,101711875 |
|8| \(18,62,29,20,0\) | 505–513 | 141896,675974,596108,57394,106648 |
|9| \(16,58,21,22,1\) | 509–513 | 51707906,84937729,39129088 |
|9| \(15,49,24,24,2\) | 515–517 | 59265024,50348130 |

Thus 131 belongs to fixed-short intervals at **three consecutive orders**, and the 8/9 order bands overlap at 509,511,513. On the order-nine 509–513 band the number of 7-cycles is also fixed at 76: **the only change is 14,15,16 spanning 9-cycles**. The 515–517 band gives adjacent continuation but is a different order-nine fiber. These are attained subintervals, not claims of maximal width or asymptotic overlap.

For replay, build the mask tournament, enumerate odd cycles once by starting at their smallest label, and store their vertex masks. Count the specified disjoint pairs/triples by bitwise intersections. Independently count paths by \(D(S,v)=\sum_{u\in S-\{v\},u\to v}D(S-v,u)\), starting \(D(\{v\},v)=1\). Both computations agree on every listed mask. To check the distinctive 509–513 band by the cycle ledger, its fixed short weight is \(1+2(16+58)+4(21+22)+8=329\); adding \(2(76+14),2(76+15),2(76+16)\) gives the three counts.

## 2. The correct two channels at a shared root

Let \(A,B\) be induced strong pieces identified only at \(v\), with every exclusive cross arc from \(A\) to \(B\). Define \(D_A=H(A-v)\), \(U_A=H(A)-D_A\); similarly on \(B\). The weight of packs with **no mixed cycle** is
\[
H(A)H(B)-U_AU_B.
\]
The lost product consists exactly of the packs trying to use \(v\) twice.

On \(A-v\), define \(E_A,O_A\) by taking each nonempty path whose first vertex is beaten by \(v\), weighting it by the Hamiltonian count of its complementary vertices in \(A-v\), and separating by the parity of its number of vertices. On \(B-v\) take the dual paths, ending at a vertex that beats \(v\). Every mixed cycle must be \(v,A\text{-path},B\text{-path},v\). Hence
\[
 H(T)=H(A)H(B)-U_AU_B+2(E_AE_B+O_AO_B).
\]
The factor comes from the new mixed cycle, and the other packs on its complement multiply since that complement is an ordinal join. This is a cycle interpretation of the [rooted amalgamation calculus](../../session197/path-polynomials/ROOTED_ORDERED_AMALGAMATION.md). For two rooted triangles the correction is \(-4+4=0\): forced mixed cycles need not raise the path count.

Writing \(S_i=E_i+O_i\) and \(Q_i=E_i-O_i\), the mixed contribution is \(S_AS_B+Q_AQ_B\). If a change fixes the local \(H,D,S\), the remaining effect across the seam is exactly \(\Delta Q_A\cdot Q_B\); a balanced receiver \(Q_B=0\) cannot read it. Under independent changes on the two sides satisfying those same fixed reads, the mixed finite difference is \(\Delta Q_A\Delta Q_B\), a multiple of four. This isolates the parity coordinate a recursive seam has to remember. It does not show every such formal state change has a tournament implementation.

## 3. Main obstruction: no finite menu of repetition templates can widen these fibers forever

A repetition template consists of finite marked exterior, finitely many ordered banks with fixed finite tiles, and fixed orientations determined by tile position and relative copy order. Each bank may use any number of copies, independently of the other banks. For clarity, once two copies in the same bank are ordered, their cross comparisons depend only on the two sites in the tiles; across banks the comparison depends on the bank and sites. Between a bank and the exterior the comparison depends only on the tile site and exterior vertex. This allows arbitrary finite tiles, several live guards, and arbitrary seam directions of that prescribed form. It does not allow unbounded new positional roles.

**Theorem.** For every finite menu of these templates there is a constant \(K\) such that, for any two boards from the menu with equal counts of individual odd cycles of lengths \(3,5,\ldots,K\), all their individual odd-cycle counts agree. In particular, at each sufficiently large common order, if the two boards are in the same full short fiber then they have the same \(H\). So every fixed-short fiber produced within this menu is eventually a singleton **in the height coordinate**, even with all repetition knobs free. There may still be many different arrangements at that one height.

**Proof.** For fixed cycle length \(k\), its count in a template is polynomial in the vector of copy counts. A cycle uses at most \(k\) distinct copies in each bank. If its chosen sites and the relative order of those occupied copies are specified, the copies can be located in \(\binom{t_i}{r_i}\) ways in bank \(i\), and all the relevant orientations are invariant under this choice. Sum over the finitely many relative patterns (root or divide by rotation consistently).

For two templates use independent variables \(\mathbf t,\mathbf u\). All the count differences
\[
 f_k=c_k^{(1)}(\mathbf t)-c_k^{(2)}(\mathbf u),\qquad k=3,5,7,\ldots
\]
lie in a polynomial ring over \(\mathbb Q\) in finitely many variables. The ascending chain of ideals \((f_3),(f_3,f_5),\ldots\) stabilizes by the Hilbert basis theorem. If its first finitely many generators vanish at the two chosen tuples, every \(f_k\) vanishes there. Take the maximum cutoff over pairs in the menu, including each template paired with itself. At common order \(n\ge K+3\), the required individual counts are short. The long-count contribution then agrees; so does the whole short packing contribution by the fiber definition. This proves the height assertion. **No density or one-parameter assumption on the lengths is needed.**

### An effective one-bank version

Suppose the bank is a single homogeneous transitive block of length \(t\) and the exterior has \(d\ge1\) vertices. Two boards of the same order whose homogeneous blocks have different sizes can be compared at the common smaller block size by moving any surplus clones into the exterior. Let \(K=3d+1\) and \(B=2^d d!(d+1)^K\). If \(t\ge K(B+3)\), individual odd counts up to \(K\) already determine every individual odd count *among all such boards*, even when the \(d\)-vertex exterior wiring and the block's contacts vary with \(t\).

To see this, delete the block from an oriented cycle. If \(m\) exterior vertices remain, retain their cyclic order and mark the \(j\le m\) gaps visited by the block. Root the exterior cyclic order at its least marked exterior vertex. For any selected set of \(b\) block vertices the assignments to the \(j\) named nonempty gaps number \(j!\,{b\brace j}\), the number of surjections. The order in each gap is forced. Thus for fixed \(k\) the count is
\[
 c_k(t)=\sum_{m=0}^d \binom{t}{k-m}\sum_{j=0}^{m} a_{m,j}\,j!\,{k-m\brace j},
\]
where \(a_{m,j}\) counts the allowed cyclic exterior patterns with \(j\) marked gaps, dependent on the exterior template but not \(t\). Indices with \(k-m<0\) are omitted, and \(j=0,b=0\) has weight one; no cycle is wholly in the transitive block. For \(3\le k\le K\) each binomial coefficient's multiplier has magnitude at most \(B\) (at most \(d!2^d\) exterior choices and at most \(d^K\) assignments). Differences have the same bound. The largest nonzero term of a difference cannot cancel at \(t\ge K(B+3)\): consecutive descending binomial terms have ratio at most \(k/(t-k+1)\), and the sum of all smaller magnitudes is less than that largest term's binomial magnitude. Equality thus implies each binomial coefficient agrees.

For each fixed \(m\), take \(m\) consecutive odd lengths \(k\) in \([d+1,3d+1]\), using \(k\ge3\). The associated binomial coefficient index \(b=k-m\) is positive. The difference of its multipliers is an exponential polynomial in \(b\) with bases \(1,\ldots,m\), by inclusion-exclusion for surjections. Along one parity of \(b\) the distinct bases become \(1^2,\ldots,m^2\). The Vandermonde matrix of those \(m\) samples is invertible, so the difference vanishes at every positive \(b\) on that parity. The pure exterior case \(b=0\) was checked directly at odd \(k\le d\). This recovers every odd length. Consequently any family with genuinely nonzero fixed-short width and such a block dominating the order must grow an exterior at least on the scale \(\log t/\log\log t\); a bounded exceptional core is not enough.

## 4. Continuation digits: use sets of profiles, not a precommitted branch

This section refers to the [scale-nine square-sum certificate](square_sum_nine_gluing_20261209/README.md), not to a tournament lift. With the **actual** input parities counted as part of state, the 40 certified table rows give 9,42,190,871,3990 readable words of lengths 1 through 5 from either parity of F. Here a word may end at any state, not necessarily F. The first lexicographic missing word at depth two is \((4,5)\) on even input and \((5,4)\) on odd input. On even input, after \(4\) the certificate has only R4, whose available next digits are \(4,10\). The missing-prefix address block at depth \(k\) contains \(9^{k-2}\) consecutive integers: changing a later digit cannot repair that certified gap. This is about the existing table, not an impossibility of a square-sum assembly outside it.

If the target word is known, the right nonconstructive closure criterion is weaker than requiring each individual profile to have all outgoing labels. Keep the **set** of profiles reachable for each prefix and replace it on a digit by the union of all compatible successors. All finite words are accepted exactly when the empty subset is unreachable in this finite subset graph. This allows a choice of earlier output profile to depend on later digits. It applies to any genuinely certified marked construction, including an eventual Chan–Pak digit table. Simply widening around a sparse reset code by sublinear halos cannot fix a missing prefix of linear scale; adding alternative profiles on preceding digits is a different mechanism.

The positive 509–513 band suggests a search target: growing contact complexity that changes a spanning cycle while keeping all smaller packing types unchanged. The theorem rules out achieving that merely by putting fixed pieces on more and more repeated guards. No asymptotic interval overlap or unconstrained digit system is established.


## Addendum: fixed cutoff is genuinely different from the moving cutoff

There is a positive near miss with two apices and unfixed tape structure. For any **fixed** \(L\), long words of binary contacts can hide all pack profiles through length \(L\) and still move the height macroscopically. Use recursively \(U_0=0,V_0=1,\ U_{r+1}=U_rV_r,\ V_{r+1}=V_rU_r\). The noncommutative product \(\prod_i(1+X_{w_i})\) records scattered subword counts; its difference at the next level is a commutator with an element with zero constant term. Thus \(U_r,V_r\) agree through degree \(r\) (cf. [Thue–Morse subword equivalence](https://arxiv.org/abs/1812.07330)). In the two-apex model a pack of cycles of length at most \(L\) occupies at most \(2L\) spine sites, so arbitrary replacements of blocks \(U_r\leftrightarrow V_r\), for \(r\ge 2L\), preserve that profile in every surrounding tape.

To make the concealed bit visible to \(H\), take a left bank where \(A\) always beats the spine and \(B\)'s contact word is programmable; take a right bank at least as long where both apices lose. Fix the mutual comparison. With both apices in either specified order, assign spine sites to the three increasing runs independently. Except with probability at most \(4(2/3)^\ell\), where \(\ell\) is left length, the two run beginnings after apices lie in the left bank and the two run ends before apices lie in the right. Only the first contact of the run after \(B\) then tests the programmable word. For spine size \(m\), \(H/3^m\) is consequently \(2/3\) times the discounted contact word at \(x=2/3\), with absolute error at most \(8x^\ell\).

The block difference at that discount is nonzero: its signed word is \(\prod_{i<r}(1-x^{2^i})\) up to sign. Independent block choices have successive place ratio \(\lambda=x^{2^r}<1/2\), so the first disagreement dominates the entire suffix. Appending a fixed sufficiently long left guard makes the error smaller than half the minimum spacing for any number \(j\) of variable blocks. This gives \(2^j\) distinct heights spanning order \(3^m\), but the two alternatives at the first block still leave a macroscopic gap **within this subfamily**. It also does not control the ledger with a cutoff moving up to \(n-3\): the block length used to hide a depth-\(L\) observation grows exponentially in \(L\). This is the distinction between proving a wide range at fixed short depth and proving overlap at the actual long-cycle boundary.
