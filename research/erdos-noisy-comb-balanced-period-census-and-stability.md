# Noisy comb: exact optimal period census and quantitative stability of all nearly optimal banks

2026-12-23. Extends [exact noiseless comb](https://github.com/eliottcassidy2000/math/commit/99bcf586a71720d91f0076e5ce6aeecd7684e1c5) and peer [noisy leading-density proof](https://github.com/eliottcassidy2000/math/commit/f2d2be692f5079e80aa7098e47c2ea7ed3c7f8a9). The new results are classification of **all** saturated periodic marked packets, their rotation census, and a stability theorem for arbitrary, even nonperiodic, banks.

Same common-depth comb with N>=2 leaves, one leaf attached at each spine index. Normalize distances to LCA modulo q=m/gcd(m,2)>=2. Required Hamming distance D=2e+s+1 for e errors and s erasures. Repeated reads allowed. Known offset compares at zero relative shift, unknown offset requires all shifts. We use q+1=L below.

## 1. Sharp density and exact characterization of optimal periods

An alias pair (u,u+q) can differ at zero shift only on its q+1 closed attachment interval. Thus D floor(N/(q+1)) reads are necessary for either known or unknown offset, by disjoint intervals. This remains true with arbitrary pendant depths.

Consider any nonnegative integral periodic one-step pendant count w=(w_0,...,w_q), of sum D and period L. A mark at i changes its own leaf's residue by +1 relative to the spine value; other leaves have ordinary LCA reading. For alias targets u,u+bq, exactly their two endpoint marks and interior marks not congruent to u mod q distinguish them at zero shift. Hence:

    Every same-residue pair on the infinite tape has distance at least D
    iff max_i w_i <= floor(D/2).

Necessity: b=2 misses the shared middle point and counts every other phase exactly twice, so distance=2(D-w_(u+q)). The b=1 pair always counts D. Sufficiency for b=2 is the same identity. For b>=3, restrict to the first 3q+1 attachment sites including u. Every phase modulo q+1 occurs at least twice there. The only possibly excluded sites are u+q,u+2q,u+3q, whose phases are distinct modulo q+1. Consequently every phase occurs at least once among distinguishing sites, so distance>=D. This argument treats arbitrary gaps with no averaging.

For D>=2 such a profile exists (e.g. floor(D/2),floor(D/2),D mod2 in the first three phases, zero elsewhere). Rotate the packet to minimize its finite N-site mass, at most floor(DN/L) by averaging. Add D terminal-spine queries to protect different target residues, and D root queries for unknown offset to protect every nonzero translation. Thus both densities are D/L, with finite upper bounds floor(DN/L)+D known, +2D unknown. D=1 has no balanced saturated profile, and the previously proved optimal density is instead 1/q. This independently confirms the peer's discontinuity.

## 2. Exact packet census, including rotations

The number of named optimal profiles is

    A(L,D) = binom(D+L-1,L-1)
             - L binom(D-floor(D/2)-1+L-1,L-1).

Indeed at most one entry exceeds floor(D/2); subtract its compositions by stars and bars, with disjoint forbidden sets. In particular A(L,1)=0, A(L,2)=binom(L,2), A(L,3)=binom(L,3). For L=3 and D=1,...,8 the values are 0,3,1,6,3,10,6,15. These are optimal equal-density packet profiles, not the number of all finite minimum banks.

A rotation of order r>=2 fixes a packet iff r divides D and the packet is r repeats of a length L/r unrestricted composition of D/r. The peak constraint is automatic because D/r<=D/2. By Burnside the number of cyclic packet necklaces is exactly

    [ A(L,D) + sum_(r|gcd(L,D), r>=2) phi(r) binom(D/r+L/r-1,L/r-1) ]/L.

In particular the apparent symmetry depends on the actual multiplicity and the physical clock length jointly. An arbitrary near-minimum bank need not be globally periodic.

## 3. Stability: every near-optimal bank has only bounded seam mass

Let W_i be total read multiplicity at attachment i, P_i the multiplicity of reads whose exceptional residue is *unchanged* (normal/spine reads including pendant depths congruent to their attachment). For an alias pair j,j+q the zero-shift Hamming distance is exactly

    H_j = sum_(i=j..j+q) W_i - P_j - P_(j+q).

Interior attachments always distinguish, and endpoints distinguish only if marked. Thus for every valid bank, known or unknown offset, its interval excess

    delta_j = sum_(i=j..j+q) W_i-D
            >= P_j+P_(j+q) >=0.

Set K=sum_i W_i, S=(q+1)K-D(N-q), N>=q+1. Summing over all N-q alias windows and observing every read counted at most q+1 times gives

    sum_j delta_j <= S.

As all excesses are nonnegative integers, at most S windows are non-tight. On any consecutive run [a,b] of T=b-a+1 tight windows, the W sequence on [a,b+q] is L-periodic (subtract successive equal sums), and w has total D. Also P_j=P_(j+q)=0 in each such window. If T>=q, these endpoint intervals cover [a,b+q], so all reads there are genuine marks. If T>=2q+1, every one of the L phases is tested by an entire j,j+2q alias pair inside the run: choose j=a,...,a+q. Its distance is 2(D-w_(j+q)), forcing the balanced peak criterion. Hence all sufficiently long tight runs are precisely the optimal periodic packets above in their attachment multiplicities.

Take the long run start positions as disjoint intervals of periodicity. There are at most S+1 such intervals; aside from the last q sites, excluded positions consist of at most S bad windows and at most 2q(S+1) short-run starts. Thus all but at most (2q+1)S+3q attachment sites lie in balanced-period runs. For a minimum unknown-offset bank the constructive upper bound gives S<=D(3q+2), independent of N. More generally, K<=DN/(q+1)+o(N) for fixed q,D implies all but o(N) sites lie in balanced packets (with o(N) seams). This is a quantitative local structural theorem for even nonperiodic and arbitrary-depth probe banks, not merely a density calculation. Marks in a clean run may have other nonzero exceptional residues; the classification is of their multiplicities, so it does not assert that all choices of exceptional values satisfy unknown-offset constraints without boundary calibration.

## Exact verification

Enumerated all 24,249 compositions with q=2..7, D=1..8; 17,961 pass. For each checked every phase and gap b=1..6, 1,049,400 comparisons, and verified equivalence to the peak rule. Independently counted 2,529 cyclic necklaces in 48 parameter cases and matched the Burnside formula. For 594 finite calibrated noisy banks (q=2..12,D=2..10,N in {2,3,7,12,25,43}) checked 128,106 full pair/shift histograms. The stability bound is analytic and does not assume these finite limits.

## Three archive lanes and the simultaneous peer result

- [Weighted exact Lucas nested banks and interval roundup](https://github.com/eliottcassidy2000/math/blob/6659c580149dce33855c832c3628db3b272ba177/research/gilbreath-lucas-weighted-nested-banks-and-interval-roundup.md): quota conservation and actual discrete starts, here the exact sliding interval quota forces period L. In contrast D=1 optimal banks do not scale to D>=2 optimal density.
- [THM-2388 thirteen-root multiplicity reflection / blocker-caged toothpick law](https://github.com/eliottcassidy2000/math/blob/6659c580149dce33855c832c3628db3b272ba177/01-canon/theorems/THM-2388-thirteen-root-multiplicity-reflection-and-blocker-caged-toothpick-law.md): a local excess ledger constrains a larger growth object. Our literal nonzero window excess bounds how many physical seams may deviate from periodicity.
- [Eight-mark carry clock necklace multiplicity and chirality](https://github.com/eliottcassidy2000/math/blob/6659c580149dce33855c832c3628db3b272ba177/research/weil-eight-repunit-entropy-optimal-carry-necklace-multiplicity-chirality.md): distinguishes named words from rotation classes. Here Burnside counts the balanced optimal multiplicity necklaces exactly, and repeated shorter periods automatically satisfy the geometric peak condition.
- Peer [modular path Ferrers bank census](https://github.com/eliottcassidy2000/math/commit/5fa35e9f925d26d176e542a03f4ed915ea4b5a13): restricted spine-only interval covering decomposes into D layers. Pendant marks instead have genuine nonlinear geometric coupling: D=1 cannot realize the saturated q+1-period, every D>=2 can. The two censuses should be kept distinct. Exact finite noisy comb boundary tariffs remain open.

No original open Erdős conjecture, Gilbreath or Collatz claim follows.
