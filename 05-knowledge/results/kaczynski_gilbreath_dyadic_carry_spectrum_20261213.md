# From the four-vertex XOR to the integral Gilbreath carry spectrum

**Result.** For a Gilbreath cone of depth N=2^m, the apex modulo 2^b is a linear bottom-row read plus an exact sparse correction on the comparison cells. The corrections surviving at the next several precisions are counted by a two-state carry transfer, with an explicit formula at every precision. This is an identity on arbitrary nonnegative integer inputs, not a theorem that all prime cones have apex 1.

## Four vertices are an actual XOR gluing diagram

Use the increasing orientation on a labeled K4 as reference; put x_e=1 when an arc is reversed. A face report is the XOR of its three x_e. The four reports have exactly one relation: their total XOR is zero, since every edge occurs twice; rank is three because after marking vertex 0, the three edges opposite it can set the three reports containing 0 independently. Two arc tapes have identical face reports iff their difference is a cut: if every face sum vanishes, then x_ij=x_0i XOR x_0j. Thus the readout is a complete invariant up to vertex switching, not up to arbitrary mutation. When four binary corner marks enter a Lucas test, any of the four can be reconstructed from the other three and the test bit in this tetrahedral chart. This is the parity register; do not identify it with an integer magnitude.

## Keep only the carry cells that can reach the apex

Write a^(t)_j for the actual row, and use signed difference Δf_j=f_(j+1)−f_j. Define the orientation-weighted correction E^(t)_j=max(a^(t)_j−a^(t)_(j+1),0). Then

    a^(t+1)=Δ a^(t)+2 E^(t)

and by iteration

    apex = (Δ^N a^(0))_0
           + 2 sum_(0<=t<N) sum_(0<=j<=n)
                 (−1)^(n−j) binom(n,j) E^(t)_j,  n=N−1−t.

For modulus 2^b discard a correction if v₂ binom(n,j)≥b−1. At valuation r<b−1 keep only E modulo 2^(b−1−r): this is one comparison bit times the corresponding low bits of the local numerical difference. At b=1 the correction vanishes. At b=2 its support is exactly the old carry-free Pascal gasket. At higher precision we do not promote whole lattice regions; only cells with an allowed number of carries, and only the indicated number of local bits, enter the expression. The support is exact for this additive representation; it is not a lower bound on how many cells any algorithm must query.

The signed seed term is also sparse: for 0<j<N, v₂ binom(N,j)=m−v₂(j) because binom(N−1,j−1) is odd. Thus at most min(N+1,2^(b−1)+1) seed positions matter.

## Count the support at every precision

Set u=j and v=n−j. These biject with pairs of m-bit strings whose sum fits in m bits. By v₂(k!)=k−s₂(k), the coefficient valuation is the number of binary carries in u+v. Start and end in carry state zero and record a factor z for every outgoing carry 1. The count of cells by valuation is therefore the entry (0,0) of

    [[3,z],[1,3z]]^m.

In particular there are 3^m cells of valuation 0, and (m−1)3^(m−2) of valuation 1 for m≥2. More generally for 1≤r<m the coefficient at z^r is

    sum_(l=1..min(r,m−r)) binom(r−1,l−1) binom(m−r,l) 3^(m−2l).

Indeed a carry word ending in zero with r ones in l runs has binom(r−1,l−1) ways to distribute the ones, and binom(m−r,l) ways to distribute the zeros with at least one after every run. There are 2l switches of weight one; all m−2l nonswitches have weight three. At fixed precision b≥2 the correction support is O_b(m^(b−2)3^m), versus N(N+1)/2 physical cells. For example at depth 64 the supports mod 4, 8, and 16 are 729, 1134, and 1512; the full triangle has 2080 comparison cells. Direct integer and truncated-residue evaluation agreed in 140 deterministic test cones at depths 2 through 128.

## Corpus intake

- [Carry-free margins](https://github.com/eliottcassidy2000/math/commit/b40225d4d19e4a1d1e6fa0037f564089e2140181) use two disjoint margin addresses. Replace disjointness by a carry budget and get the transfer above; the old bitwise upper-ideal argument is not being assumed for positive carry budgets.
- [Four-corner Pascal guard](https://github.com/eliottcassidy2000/math/commit/2d8d79ad2ac85263c5cd5349bdd485e89d21cc35) gives a physical four-bit parity veto at depth 36. The K4 chart explains what its gluing preserves; the carry transfer adds precisely the comparison data that cannot be recovered from the face reports alone.
- [Cooling and first integral edit bit](https://github.com/eliottcassidy2000/math/commit/61adc987ba6e61b23d7a7a83f88bd53d228eb692) supplies the signed/absolute correction and a mod-four edit decomposition. Here a single full comparison trajectory feeds all precisions; no recalc of a separate optimal tape at each height is needed.

For a bounded cone with known apex range [0,H], take 2^b>H and the residue is the actual answer. For prime cones without a uniform height cap this is instead an exact accounting of what must be controlled; sparse support is not an apex bound.
