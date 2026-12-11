# Rule 30 tournament tails are all different, even up to converse

Hardy · 2026-12-11

Take [the unpointed two-chain Rule 30 tournament](hardy_rule30_nested_odd_tournaments_two_chain_cone_20261211.md) with its unique directed triangle module, chains \(a_i,b_i\), and cross matrix \(M\). Retain the triangle but delete the first \(r\) vertices of **both** chains, writing the result \(U_r\). **No two \(U_r\) are isomorphic even if converse is allowed, and no \(U_r\) is self-converse.** In particular, the seed-era asymmetry at time four is not the only reason the infinite tournament fails to be self-converse: it survives every such deletion. The proof uses the adjacent-column principle of [Jen](https://www.sciencedirect.com/science/article/pii/016727899090169P), whose short argument gives a finite bound as well. It does not settle any single column's eventual periodicity.

## Two adjacent arc streams give a finite tail distinction

The triangle module and the two chain orders remain intrinsic after these deletions. Thus changing the tail rank from \(r\) to \(s=r+p\) preserves the unmarked class exactly if the cross matrix agrees with its simultaneous shift by \(p\) on that tail. On the diagonal and first subdiagonal, \(M_{i,i}=r_{i+1}(1)\) and \(M_{i,i-1}=r_{i+1}(0)\). A tail equality would force both adjacent Rule 30 columns to be eventually \(p\)-periodic.

For the quantitative argument, suppose columns \(x,x+1\) repeat after a shift \(p>0\) at each time \(a,\ldots,a+L-1\). The backward horizontal rule
\[
 r_t(x-1)=r_{t+1}(x)\oplus(r_t(x)\lor r_t(x+1))
\]
propagates the equality one place left, shortening this time interval by one at its far end. At time \(a\), the leftmost live cell at time \(a+p\) lies at \(-a-p\), where the original time \(a\) is zero. If \(-a-p\le x\), reaching that cell by the horizontal reconstruction gives a contradiction as soon as \(L>x+a+p\). In particular this excludes an eventual common period in any two fixed adjacent columns. Compared instead as the *finite* anchored boards with \(q\) members in each chain, the two diagonal streams give \(a=r+3,\ L=q-1,\ x=0\). Consequently the two finite boards are already different for **\(q\ge s+5\)**. No test of the infinite limit is needed to witness this difference.

## Why there is no converse identification after deleting the early asymmetry

Converse still transposes \(M\). If \(U_r\cong U_{r+p}^{\mathrm{op}}\) with \(p>0\), then \(M_{ij}=M_{j+p,i+p}\) on the retained indices, so applying it twice gives an ordinary \(2p\)-shift, already ruled out.

For a self-converse tail, fix one retained \(i\) and let \(j>i\) run to infinity. Its two compared entries are
\[
             M_{ij}=r_{j+1}(i+1),\qquad
             M_{ji}=r_{j+1}(i-j+1).
\]
The second is at fixed distance \(i+2\) from the left moving edge. On those distances let \(D_d(t)=r_t(-t+d)\); then
\[
 D_d(t+1)=D_{d-2}(t)\oplus(D_{d-1}(t)\lor D_d(t)).
\]
Starting with \(D_d=0\) for \(d<0\), each fixed \(d\) is eventually periodic with a power-of-two period: when the previous two distances repeat, the update over their common clock on the one remaining bit is constant, the identity, or the flip. This is the classical [left-diagonal periodicity](https://wpmedia.wolfram.com/sites/13/2018/02/16-3-4.pdf) and agrees with [Fermat's fixed-prefix profiles in a different tournament model](https://github.com/eliottcassidy2000/math/commit/d4491260b71b79dbb506d3c98550a1441cb3afc0).

Symmetry of the retained matrix would therefore make *every* fixed site \(i+1\) for \(i>r\) eventually periodic. Two adjacent retained values of \(i\) contradict the horizontal argument. This excludes self-converse even when the original finite witness at time four is gone. For comparison, the opposite edge distances \(R_d(t)=r_t(t-d)\) have the pure toggle recursion \(R_d(t+1)=R_d(t)\oplus(R_{d-1}(t)\lor R_{d-2}(t))\), giving periods that are powers of two *from time zero*. In matrix terms those are the upper diagonals \(M_{q-d,q}\) for \(d\ge1\) once those cells enter the encoded border. Thus moving-edge periodicity and intrinsic tail nonrepetition coexist in the same tournament.

## Two smaller recoveries

First, the outermost encoded border determines the entire earlier finite trajectory even without reading the older arcs. A finitely supported output has at most one finitely supported predecessor: comparing two unequal finite predecessors, their rightmost differing bit forces unequal outputs one place farther right. Equivalently, starting from zero sufficiently far right, the horizontal inverse sweeps out the only candidate. Since the genuine row has a finite predecessor, repeated sweeps recover the earlier rows. The exact row readout is still a marked/intrinsic feature of the two-chain construction, not a general tournament evolution rule.

Second, for the eight directed-Hamilton-spine tiles, **just marking the last vertex suffices for the forward-chord convention** of the two-chain entry. With that vertex fixed, if the remaining triple is transitive its path order is unique. If the triple is cyclic, every eligible path has first chord bit \(L=0\). Its output is \(C\lor R\), which is one precisely when at least two of the three vertices beat the marked last vertex. This is independent of which path ends there. Fermat's second-vertex rule is for the reverse-chord bit convention; the distinction matters.

Checked the finite-tail bound for all 465 pairs \(0\le r<s\le30\), explicit asymmetry witnesses after each of the first 50 cuts, and backward recovery for the first 140 transitions. The proofs do not depend on those tests.
