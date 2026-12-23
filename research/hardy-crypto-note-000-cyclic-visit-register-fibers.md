# Cyclic session 35/223 — 000000: the visit-register fibers

Source: [pinned README](https://github.com/anthropics/crypto-notes/blob/a9d52cd52f439085d5bcb306a8c318cd258878e9/notes/000000-readme/README.md). It is an index/disclaimer, not a theorem. This is independent discrete mathematics about Eliott's cyclic-session protocol, complementing Kaczynski's coverage-time distribution and Gauss's mechanical starts.

## Theorem
Let N sites form a circle, A readers start with occupancy vector x in nonnegative integers with sum A, and each visits t consecutive sites (1<=t<=N). The accumulated visit register is L_i=sum_{j=0}^{t-1} x_{i-j}. Put g=gcd(N,t), m=N/g. Then:
1. The integer kernel consists of vectors constant c_r on each congruence class mod g, with sum c_r=0. The rank is N-g+1. For fixed A the covariance of the random register has rank N-g for independent uniform starts (A>0).
2. For an attainable L, normalize each residue class of any preimage x by subtracting its minimum, giving a unique nonnegative base b. Let B=(A-sum b)/m. Exactly binom(B+g-1,g-1) occupancy vectors have that L. In particular the register always determines x if g=1 or A<m. Conversely if g>1 and A>=m, some register is ambiguous.
3. The number D_A of attainable registers has ordinary generating function (1-z^m)^(g-1)/(1-z)^N. Thus D_A=sum_{j=0}^{g-1} (-1)^j binom(g-1,j) binom(A-mj+N-1,N-1), with negative-degree terms zero.
4. The nonzero Smith factors of the integer window map are 1 repeated N-g times and t/g. Its saturated image consists of vectors whose sums on each residue class mod g are equal. Actual image adds the condition sum L divisible by t.

## Proof
Subtract successive entries: L_i-L_{i-1}=x_i-x_{i-t}. The t-step cycles are precisely the g residue classes mod g, giving the kernel after imposing L=0: each window contains t/g indices of each class. Thus the minimum-normalized base is intrinsic to L. Every allowed preimage is b plus nonnegative class constants summing to B, a weak composition. To count bases per class multiply (1-z^m)/(1-z)^m; then choose B by the factor 1/(1-z^m) since every B yields exactly one register. Ambiguity witness when A>=m: place one unit on each index of one of two residue classes, with the same remaining A-m mass outside this choice. For fixed A, the covariance of x is (A/N)(I-J/N); its image by the window map has rank N-g. Its eigenvalues at nonzero circular frequency k are (A/N)|sum_{j=0}^{t-1} exp(2pi i kj/N)|^2, with zero at nonzero multiples N/g.

For integer L, its consecutive differences integrate to an integer x on each t-step cycle iff each residue-class sum equals the preceding residue-class sum. When so integrated the discrepancy between L and the produced window is a constant d. Class shifts change it by t/g; N*d is divisible by t precisely when t/g divides d. Hence the image has index t/g in the saturated image (constant d realizes all classes), and the quotient is cyclic, proving Smith assertion.

## Replay
170,163 occupancy vectors, 144,181 fiber counts across 378 choices N=2..10, t=1..N, A=0..6. Enumerate weak compositions of A in N slots; group by exact circular sums; check each fiber size and coefficient formula. With N=223 prime, every partial round 1<=t<223 identifies the entire initial occupancy vector from aggregate per-site visits alone, though it does not identify agent names. At t=223 only one register remains, with all entries A. This distinguishes complete coverage from loss of origin information.

## Three archival bridges
- [Consecutive circulant isomorphism census](https://github.com/eliottcassidy2000/math/blob/3c639e769b7b214031254df57334d314f0e5052c/04-computation/consecutive_circulant_iso_kps1.py): interval-offset convolution as a circulant matrix rather than a raw list of visits.
- [CRT clock marginal cycle-fault budgets](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/crt-clock-marginal-cycle-fault-budgets.md): residue-classes as independent invisible shifts; their total budget is a composition.
- [July mechanical boundary](https://github.com/eliottcassidy2000/math/commit/02b5a08d82714d29ff96fa7e00d3160eef04cbb5): balanced visit profiles optimize collision cost, but optimality is separate from reconstructibility.
Erdős's shuffled tuple trace-bank rank likewise separates lost named coordinates from aggregate dimensions. No cryptographic algorithm or open-problem resolution is claimed.
