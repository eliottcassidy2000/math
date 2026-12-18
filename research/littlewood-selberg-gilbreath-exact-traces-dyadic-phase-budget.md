# Selberg's two sampling registers and Gilbreath's exact phase budget

**Scope.** [Shaibat's Hexagon preprint](https://hexagonmath.org/2612.03803v1) claims real degrees >60/13 in the ordinary Selberg class. The relevant move is the direct sum of a continuous weighted component and marked integer values on [page 4](https://hexagonmath.org/pdf/2612.03803v1#page=4); [page 7](https://hexagonmath.org/pdf/2612.03803v1#page=7) explicitly uses local uniform convergence to identify those values before applying the inverse. This note transfers the *separation of data types*, not the Gaussian estimates, degree claim, or short-interval asymptotic. No audit of the full preprint is claimed.

## The exact endpoint graph

For consecutive odd primes p_i put z_i=(p_i−1)/2 mod 2. The half-gap parity is g_i=z_i+z_{i+1}. In a local absolute-difference triangle over these half-gaps every sign choice disappears modulo 2, so the left entry at depth d−1 has parity
`W_d=Σ_{j subset-of d} z_j`,
where the subset relation is on binary digits (Lucas/Pascal). The base index is held fixed at 0. This is an interior odd-prime register, not the signed prime-2 leading wall.

A recorded half-gap total on a block [i,j) has parity z_i+z_j. Make an undirected edge ij for each such total. More generally all differences between exact marked endpoints are graph reads. A given Pascal read is forced on arbitrary bit input by the bank iff **every connected component contains an even number of its supported addresses**, counting isolated sites as components. Edge rows span exactly the even-weight vectors in each component (join vertices along paths). If the condition fails, complement one entire offending component; all differences survive but the wall bit flips. The same criterion covers arbitrary irregular blocks, erasures of measured intervals, and graphs of marked point reads obtained by adding a fixed zero reference.

On N+1 input addresses, W_1 through W_N form a basis of the global-even row space: each row has highest address d with coefficient 1, and contains an even number of terms. Therefore if the graph has c components, exactly c−1 independent wall coordinates are missing in linear information, even though any particular wall coordinate may or may not be missing. Connecting the components with c−1 extra named comparisons is optimal.

## Exact price of translated dyadic endpoint grids

Fix width B=2^b, N≥B. For a set P of phases, keep the width-B block totals beginning at every available prime rank r+jB for r in P. Each phase in P forms one chain; other sites are isolated. Write d=hB+s with 0≤s<B. The supported addresses are exactly jB+r with j a submask of h and r a submask of s. For h>0 there are 2^popcount(h), an even number, in each active residue. For h=0 there is one. It follows:

- For d≥B, W_d survives iff P contains every submask of s.
- Every W_d with 1≤d<B is invisible to these relative grids, even if P contains all B phases: its supported components have odd parity.
- To recover any specified family of high depth classes, the unique smallest phase set is the downward closure of its low residues. A single class with s having j ones needs exactly 2^j phases.
- Taking just phase 0 reads d≡0 mod B and no other high class. Equivalently, disjoint aligned tiles of B half-gaps read exactly left depths B−1 mod B. This is also (1+X)^(B−1) times the span in X^B on the half-gap tape.

The independent binary row-space replay checked 91,072 combinations of finite horizon, phase bank, and read, for B=2,4,8, all phase sets, through eight grid blocks plus a trailing block.

## Why this is not an estimate about actual prime signs

Here a half-gap total supplies an *exact parity of named endpoints*. Shaibat's continuous interpolation is not such a parity, and an asymptotic for the *number* of primes in an interval, such as [Guth–Maynard Corollary 1.3](https://arxiv.org/abs/2405.20552), does not specify the endpoint graph's missing reads. An exact positive integer total may impose further nonlinear restrictions on possible signs; the necessity statement above is for the parity model on unrestricted binary tapes, not for actual primes even under a sharp gap bound. The [older exact Lucas block-phase calculation](https://github.com/eliottcassidy2000/math/blob/92a1c8ff7a5a76b8b5808ae2072ba98bf4dac71b/research/gilbreath_exact_lucas_block_phase_and_four_block_toll_20261214.md) retains phases in its nonlinear repair. The next arithmetic task is to bound or relate the missing component sign offsets on actual prime windows, rather than trying to invert a density average as if it supplied those marks.
