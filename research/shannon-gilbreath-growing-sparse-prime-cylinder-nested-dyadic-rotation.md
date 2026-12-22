# Nested dyadic double-hit compiler: growing-sparsity linear-log height

22 December 2026. Replace the coprime CRT rotations in [Heraclitus's fixed-width binary cylinder theorem](https://github.com/eliottcassidy2000/math/blob/88306b4ad2fb30af698e8b3493aa9a6dda60e644/research/heraclitus-gilbreath-binary-cylinder-prime-rail-linear-log-height-bourgain-crt.md) by nested dyadic rotations. This enables local merging with only a factor two enlargement per merged gap. It complements Parmenides's growing-width Fourier route.

**Theorem.** N=2^k, I any r distinct bit positions, all p0+2ci at indices i with i_b=0 for every b in I are distinct positive primes. There is an absolute C such that whenever r <= (1-epsilon) log_2 k for any fixed epsilon>0,

    log(2c) >= N exp(-C (r+2)^2 2^r)

for all sufficiently large k (uniformly in I). In particular log(2c)>=N^(1-o(1)) uniformly in that whole growing-sparsity range. Thus N<=(log(2c))^(1+o(1)) when r can be almost log_2 log_2 N, rather than only fixed r or O(sqrt(log log N)). Constants are not intended to supersede the sharp one-bit half-strip coefficient.

For each fixed r, the same construction gives an explicit (small) lower coefficient depending only on r. Any bounded k cases can be absorbed in the corresponding bound.

## 1. Merge only the actual gap, not a global prechosen scale

Start with r+2 singleton clusters consisting of the marked bits and sentinels -1,k, in sorted order. Define S as the sum of the spans (last minus first) of all clusters. Whenever two neighboring clusters have gap at most S+4r+5 (distance between their nearest endpoints), merge them. Each merge increases S by exactly that gap. Hence, after m merges,

    S <= (4r+5)(2^m-1).

At most r+1 merges occur. In the theorem's growing range this upper bound is o(k), so the two sentinel clusters cannot merge (their union alone would have span k+1). At termination all gaps exceed S+4r+5.

Let the bottom cluster's last real bit be b0 (b0=-1 if it is empty), and M0=2^(b0+1). Let b be the first position in the top cluster (b=k if no real bits), and B=2^b. Then requiring i=0 mod M0 handles the bottom cluster, and restricting i<B handles the top. Intermediate cluster j has lowest and highest bits l_j,u_j, span s_j=u_j-l_j, period M_j=2^(u_j+1) and a sufficient normalized window [0,w_j), w_j=2^(-s_j-1).

## 2. Nested phase selection (no coprime denominators)

Define D_0=M0, D_j=D_(j-1) 2^(s_j+4), and D=last D_j (or M0 if no intermediate clusters). Put d=log_2 D. Thus d<=S+4r.

For each j require q/M_j modulo one to be within 2^(-L_j) of 1/D_j, with L_j=d+s_j+5. Require q odd and

    B/2^(d+4) <= q < B/2^(d+3).

Fix any residue a in [0,q). Since q odd, choose t modulo M0 so a+tq=0 mod M0. Now extend t successively modulo D_j. Holding its old residue modulo D_(j-1) fixed, all extensions give a uniform grid of size 2^(s_j+4) for the ideal phase a/M_j+t/D_j. Its spacing is w_j/8, so one extension lies in the central interval [w_j/4,3w_j/4]. Keep that extension. Later extensions preserve this mark exactly because all D_j divide each other. No CRT independence assumption is involved.

At t=t0 and t=t0+D (with 0<=t0<D), ideal phases agree and actual phase error is bounded by 2D*2^(-L_j)<=w_j/8, hence all intermediate bits vanish. Both indices a+tq lie in [0,B), because (2D+1)q < B. Both also satisfy the bottom congruence. Thus *every* q-residue has two distinct physical cylinder sites.

## 3. Exact disjoint digit windows

Prescribe q's lowest bit to 1. Prescribe all bits from b-d-4 up to k-1 to zero except a 1 at b-d-4; this gives the leading range. For each intermediate cluster j prescribe the highest L_j bits of q mod M_j to the expansion of the dyadic fraction 1/D_j, i.e. one at u_j-log2 D_j+1 and zeros at the other prescribed sites. This gives error at most 2^(-L_j).

The lower endpoint of this local window is

    u_j-L_j+1 = l_j-d-4.

All cluster gaps exceed S+4r+5 >= d+5, so windows are disjoint, above bit0, and avoid the leading window. This is why the precision is LOCAL in the cluster span: its lower endpoint depends only on d, not s_j. The merge cost is factor two, not factor three.

The total prescribed digits P (including parity) obeys
    P <= 1+(s_top+d+4)+sum_middle(d+s_j+5)
       <= (r+1)d+S+5r+5
       <= (r+2)S+4r(r+1)+5r+5
       = O((r+2)^2 2^r).
The leading range also gives q>=N*2^(-P).

## 4. Analytic extraction

[Bourgain, Prescribing the binary digits of the primes II, theorem §1](https://arxiv.org/pdf/1307.0398) permits up to c0 k arbitrarily placed prescribed digits apart from the fixed odd bit, with the expected asymptotic count. In the stated growing range,

    P = O((log k)^2 k^(1-epsilon)) = o(k),

so the theorem applies uniformly. The digit cylinder contains (1+o(1))2^(-(P-1)) N/log N primes q, and log q >= (k-P)log 2=(1-o(1))log N. Each such q must divide c: otherwise the unique zero residue for p0+2ci modulo q contains two distinct actual cylinder prime sites, both divisible by q, impossible. Consequently their logarithmic product yields the claimed bound. The coefficient is genuine even when q equals one of the prime labels. For finite cases not in the growing asymptotic range, take a coefficient depending on r.

This combines the exact forced-divisor logic with a nested phase hierarchy. The need for only O(r^2 2^r) prescribed digits lets the marked count grow almost logarithmically in bit length, rather than paying exp(O(r log r)) or an assumption of equidistribution for all digit correlations.

## 5. Literal replay

BigInt fixtures with (k,r)=(120,2),(150,7),(1000,8),(1000,9),(600,10) used respectively 39,51,133,410,495 prescribed digits; D exponents 8,11,21,36,40. The last fixture is merely a deterministic compiler test: it need not satisfy the small-density hypothesis for Bourgain. For 50 exact starts in each fixture I extended t by enumerating the actual nested dyadic residue grids; both final indices had all marked bits zero and lay within B (250 checks, no failures). The cluster algorithm above is deterministic; choosing the leftmost eligible gap suffices.

The new result applies to Hadamard's paired-Pascal rail if a hitting set of the shifted pulse monomials has such a number of bits, and is strongest where there is no common bit. It still requires the literal rail and actual primes, not just OR-feasible moment repairs.

Three fresh archive mechanisms:
- [Nested binary diamond optimal register](https://github.com/eliottcassidy2000/math/commit/a61a9947eb0c5daed3033d0d88eeb8b30881cf8b) retains one address across depth refinements, here the phase t itself rather than newly chosen CRT residues.
- [Nested Chan–Pak dyadic stable image](https://github.com/eliottcassidy2000/math/commit/a07119824236cf43f6d8c05876454fbe1a311c2d) shows why a tower of powers of two can replace unconstrained clocks; here divisibility of D_j preserves old rotation marks exactly.
- [Dyadic lift obstructions invisible to proper subgroups](https://github.com/eliottcassidy2000/math/commit/51f4103422d223d8b37501a969d80215f9257eb9) illustrates the need to retain the full marked lift rather than only the previous quotient. Here the extra period D yields two actual physical representatives and removes the exceptional p0 cutoff.

No general Gilbreath proof is claimed; the advance is a uniform growing-sparsity arithmetic height fence under the stated literal-cylinder premise.
