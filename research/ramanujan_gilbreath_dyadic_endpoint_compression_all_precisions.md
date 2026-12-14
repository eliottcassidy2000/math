# Disjoint binary layer gaps compress every visible chain to its endpoints

The [dyadic endpoint result](https://github.com/eliottcassidy2000/math/blob/28dfcdc54ce75eb0f4747604882ef991d9b2b7ee/research/gilbreath_mod32_pure_cubic_threshold_and_dyadic_endpoint_compression_20261214.md) uses odd bridges in the first possible interaction digit. The same bank has a stronger integral property: **at every modulus 2^K, after arbitrary pinning within the bank, every nonzero higher comparison coefficient is redundant for coordinate certificates.** The certificate still needs the singleton/pair graph at that precision; the claim is not that the mod-16 graph is unchanged, or that higher-precision pair graphs are always bipartite.

Use the flat signed path gauge. Choose any allowed layers whose consecutive gaps have disjoint binary digit supports, including the minimal dyadic layers a=N−2^r at N=2^s−1. Gates outside the bank stay flat. Gates inside can be pinned to either sign, and for unknown gates use flip variables from any supplied board.

## A valuation bound with even bridges included

Split an endpoint interval into layer gaps n_i, with path displacements x_i and complementary displacements y_i=n_i−x_i. If every segment is feasible, Kummer gives
```
 v2 C(Σ n_i,Σ x_i) ≤ Σ v2 C(n_i,x_i).
```
Indeed v2 C(n,x)=s₂(x)+s₂(n−x)−s₂(n); there is no digit loss when summing the disjoint n_i and neither sum of x_i or of y_i can increase their total digit sums. The slack is exactly the sum of the digit losses in those last two sums. Every subdivision using allowed layers is still disjoint in this sense. Infeasible segments contribute zero paths and cannot hurt the bound.

Now freeze any allowed interior comparison signs in a bridge. Expand its signed transfer around the flat bridge. A nonempty chain of m flipped signs carries 2^m times a product of binomials whose valuation is at least the valuation of the flat bridge. Hence it cannot cancel the first nonzero digit of that bridge. **Every pinned signed bridge between allowed gates has exactly the flat bridge's valuation**, for feasible endpoints. This uses arbitrary pins inside the selected layer bank, not arbitrary unobserved signs outside it.

## Certificate consequence

A coefficient of t selected flip variables factors as 2^t times the signed prefix, the t−1 signed bridges between successive marked gates, and the sourced signed suffix (and an irrelevant sign and common even-source factor). The coefficient of just the two endpoint variables has the same prefix and suffix and the single full signed bridge. Internal baseline signs, even at omitted marked gates, do not change the signed bridge valuation just proved. The endpoint pair therefore has at least t−2 **fewer** powers of two than the full chain. This holds componentwise when several source intervals are read.

Consequently if a t≥3 chain coefficient survives mod 2^K, its endpoint pair already survives at least t−2 bits earlier. A coordinate certificate must hit every nonzero support in the flip polynomial by multilinear inclusion–exclusion. Thus it suffices, and is necessary, to hit just the nonzero singleton and pair supports. This rules out pure higher-order interactions at **any** precision inside this bank; it is stronger than excluding a chain only in its first odd-bridge digit. It leaves the unthinned pure cubes intact because their skipped gaps reuse binary positions.

An exact replay used 900 supplied boards at depths 15, 31 and 33, with arbitrary signs on allowed layers, signed source vectors, and chains of length at least three. It reconstructed coefficients by full flip-cube Möbius differences; 839 finite chain coefficients all satisfied the stated endpoint bound. This is a frozen finite comparison theorem, not a claim that thinning preserves full prime-wall data or that it proves Gilbreath.

## Converse and the exact bank census

The disjoint-gap hypothesis is also **necessary** for universal preservation of every bridge valuation under pinning. If the bank gaps are not disjoint, take the first gap m whose bits meet the union of the preceding gaps. Those preceding gaps have disjoint masks, so their sum n has exactly that union as its mask. Consider the bridge crossing the grouped gap n and then m, from index 0 at the first layer to index n at the last. Its flat value is C(n+m,n), with positive valuation by Kummer. Flip just the middle gate at index n. Precisely one path through that gate changes sign (all horizontal moves in one segment, all vertical in the other), so the value becomes C(n+m,n)−2. If the original valuation is 1 it rises, and if it is at least 2 it falls to 1. Thus a single pin witnesses every failure of disjointness.

For fixed endpoint separation H, all universally valuation-preserving banks are therefore ordered partitions of the set bits of H into nonempty gap blocks. If b=popcount(H), there are j!·S(b,j) banks with j gaps, and at most b+1 layers; the b! maximal banks simply order the individual bit steps. This gives a sharp count, not uniqueness of the conventional dyadic order. For instance a bank spanning distance 14 has three distinct bit steps and exactly six maximal orders. The statement characterizes preservation of each signed bridge's valuation under arbitrary pins, not every weaker possible definition of endpoint sufficiency.
