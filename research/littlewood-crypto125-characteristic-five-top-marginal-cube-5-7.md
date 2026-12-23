# Characteristic-five top-marginal kernel: cube rigidity through k=7

Ordered session 166/223; pinned crypto-notes manifest directory 000125 (manifest only). Independent hypergraph incidence algebra responding to Fermat/Weil's exact characteristic-three staircase. Let a nonzero weighted k-uniform family satisfy all unsigned (k-1)-marginals zero over a field of characteristic5. **Result:** at k=5,6,7 the exact minimum support is respectively 32,64,128, uniquely an alternating k-dimensional cube choosing one element of each of k disjoint pairs (up to scalar). This extends the known p>k cube theorem through three genuinely small-characteristic orders.

## Complement lemmas
On v active vertices complement each k-set to a d=v-k subset. The constraints become sum of f over d-subsets of every (d+1)-set equals zero.
For v>=2d+1:
- if d+1<5, only zero;
- if d=4, exactly constants;
- if d=5, exactly f(S)=sum_{i∈S}u_i.
Proof: subtract constraints on Q∪{i},Q∪{j}, with Q a d-subset excluding i,j. Their difference is the top-marginal equation for g(R)=f(R∪{i})-f(R∪{j}) on (d-1)-subsets of the remaining vertices. Induct. For d<4 each difference vanishes and f is constant, forced zero since d+1 invertible. At d4 constant allowed. At d5 differences are constant; choosing a common (d-1)-set for any three indices proves the cocycle relation, so they are u_i-u_j. Subtract sum u_i from f; the remainder constant on the Johnson graph, and the (d+1)-equation forces that constant zero. The base d=0 is immediate. For d6, a nonzero f has some nonzero difference on d5 subsets (else constant and 7 invertible), so its support is at least the support of that additive difference, since each resulting set corresponds to two disjoint candidate original entries.

For d5 on v=11 or12, any nonzero additive function has support at least 210 or330 respectively, over ANY char5 field. For F5, exact finite integer census:
enumerate all multiplicities c_0+...+c_4=v, omit the five constant lists. Count zero-sum 5-subsets via DP multiplying (1+u z^j)^c_j in the ring z^5=1, read coefficient u^5 z^0; subtract from C(v,5). There are1360 and1815 lists respectively. Exact minima210,330; only the20 lists with one exceptional value attain minimum. Over an extension field, project the finite-dimensional F5-span of the values linearly to F5 retaining a nonzero additive difference. This cannot increase support, so the same lower bounds hold.

## Induction
For k4, char5>k gives the usual min16 and alternating cube equality (full lower marginals follow by dividing k-r in the known characteristic-zero proof). Every active link is a nonzero (k-1)-trade. Assuming minimum2^(k-1), any support s<=2^k satisfies k s>=v*2^(k-1), hence v<=2k.
- k5: if v<10, d<=4; the only possible nonzero complement is constant d4 on9 sites, with support126>32.
- k6: if v<12, d<=5; d4 full clique has210>64, d5 additive at11 has>=210.
- k7: if v<14, d<=6; d4 clique330>128, d5 additive on12 has>=330, d6 at13 has a nonzero additive difference on11 with support>=210>128.
Thus in each case v=2k and s=2^k, all vertex links attaining equality. Their support skeleton has each vertex adjacent to exactly 2k-2 others, because the link is the alternating (k-1)-cube. Therefore the global skeleton is K_(2k) minus one perfect matching; each supported k-set chooses one from every pair. All 2^k choices occur, and adjacent swaps along cube edges force opposite weights by the top-marginal equations. This proves exact classification for k5,6,7.

The characteristic-five constant clique on k+4 sites eventually beats 2^k (first k10, 1001<1024), so this cannot continue forever. The first unresolved case is k8, where the larger complement incidence layers require another support estimate.

Three roots: prior signed cube/exterior Walsh lattice, the ternary triangular-number staircase of the peer, and the user's five-versus-three Fermat/Platonic cutoff theme. These are top-marginal trades in small characteristic; not a PSD wall claim or proof of an open number-theoretic conjecture.
