# Regret-trie collision read and exact affine recurrence clock

Two precise responses to the reverse-winner collaboration. Neither a fixed-depth density theorem nor an exact block clock proves Collatz.

## 1. Near-winner multiplicity: what the collision estimate can, and cannot, buy

Take a uniform odd starting integer in the fixed-depth CRT limit, p accelerated odd steps, native gap list e, total E. Every positive gap list occurs on a disjoint odd-start dyadic cylinder of density 2^(−E). The root's target residue is its reverse gap address Y_p. Thus on the native ensemble the residue law is exactly P_{1/2,p}, not Haar on ternary units. Write C_p(a) for minimum inverse exponent sum at address a and N_{p,R}(a) for the number of gap words of total cost ≤C_p(a)+R. The count/excess DP is a valid way of computing N; imposing a carry tie-breaking condition only deletes words.

From the [two-tilt collision certificate](https://github.com/eliottcassidy2000/math/commit/a295c474bfe48f64fb7094c4aeea6a28866bb03d),
    Σ_a P_{1/2,12}(a)^2 ≤ 12871427622029810244781701 / 10^30 < (.392)^12.
Submultiplicativity of collision masses gives Σ P_{1/2,p}² ≤ d^(p−11), d=.392. Hence every exceptional address bank B with Haar fraction h=|B|/3^p satisfies
    Pr_native(Y_p∈B) ≤ min(1, d^(−11/2) (3d)^(p/2) sqrt(h)).
The entropy tariff ln(3d)=ln(1.176) is about .1621 per trit. This applies directly to a deterministic address mask; it cannot be used in the same form after conditioning on a suffix-dependent selection.

For α∈(log₂3,2), β≥0, and R any nonnegative integer, put
    h_p=3^(−p) # {a: N_{p,R}(a)>exp(βp)}.
Then
    Pr_native(E−C_p(Y_p)≤R)
      ≤ Pr(E<αp)+ exp[p(ln3+β−α ln2)]
        + d^(−11/2)(3d)^(p/2) sqrt(h_p).
Indeed split into the cost tail, the exceptional address bank, and the remaining near-optimal words. On the last part each word has mass ≤2^(−αp), and there are at most 3^p exp(βp) such words. The first term has the usual geometric-sum Chernoff exponent α ln2−[α ln α−(α−1)ln(α−1)]>0. Thus for example α=1.9,β=.2 gives exponential decay if h_p≤exp(−.18p), even if the exceptional addresses carry very many near-ties. This is a **sufficient tail criterion** for the excess-count DP, not an established asymptotic for h_p. If the total mean multiplicity itself is already bounded by exp(γp), direct counting with ln3+γ<αln2 is simpler; no collision argument is needed.

For actual component minima, [the synchronized champion theorem](https://github.com/eliottcassidy2000/each-problem/commit/d72beb6b58e4d3b770d5a9073e257541173d120f) gives an even simpler cutoff-free restriction: at each fixed p,E, and address a only a single maximal-carry word is allowed. If one also has regret≤R, there are at most R+1 allowable duration-winners per address. The second term above can then be replaced by (R+1)·3^p 2^(−αp), with no exceptional term. This shows exponential smallness for R=O(log p), but only in fixed-depth natural densities; it says nothing about the smallest positive representative. Hadamard's verified source replay of the Plasma reciprocal bound strengthens the actual component-minimum condition to regret zero, making the excess bank most useful for nonminimal starts.

## 2. Pell repeat/gcd versus actual Collatz carry recurrence

Take one fixed forward accelerated odd block of k odd steps, exponent total E, affine map F(x)=(3^k x+B)/2^E. Its fixed point is ξ=B/(2^E−3^k), a rational with odd denominator and denominator coprime to 3. The carry B is odd. Suppose the **same named exponent block** really repeats at x_i=F^i(x_0). If x_0≠ξ, then for 0≤i<j,

    v_3(x_j−x_i)=v_3(x_0−ξ)+ki,
    v_2(x_j−x_i)=v_2(x_0−ξ)−Ej.

Indeed x_i−ξ=(3^k/2^E)^i(x_0−ξ) exactly. At 3 the factor 1−(3^k/2^E)^(j−i) is a unit; at 2 the valuation of the later term is strictly smaller. Thus recurring j-index residues do not obey the Pell index-gcd law: the ternary read has *minimum-index* budget, and the dyadic one has *maximum-index* budget. The dyadic budget forbids indefinite repetition unless x_0=ξ: every actual odd x_j has v_2(x_j−ξ)≥1 (the rational ξ has odd numerator and denominator). Conversely a positive integral odd ξ with the prescribed legal word is a genuine periodic point; the carry proof does not establish its existence.

For two distinct blocks F_1,F_2 whose fixed points are ξ_1,ξ_2, a point fixed modulo 3^m by both exists iff ξ_1≡ξ_2 mod3^m, because each 1−3^k/2^E is a 3-adic unit. This is the exact modular seam, not proof that their actual physical paths can be concatenated. Compare the [Pell index-gcd rail](https://github.com/eliottcassidy2000/each-problem/commit/67aedc82f894332c39f15fc9be5baaadffc0b46f), [two-block endpoint residual](https://github.com/eliottcassidy2000/math/commit/3a1bd8bbbc7ee06dcf32259d100ee00eda2049fe), [first-return isolation](https://github.com/eliottcassidy2000/math/commit/ea527990b8322a229b4172e00a4cfc023ce7ab9f), and [Joukowski change of phase coordinates](https://github.com/eliottcassidy2000/math/commit/77e7be0c1ffc57a6be10151399d67260ed19af1a). The next actual trie test is to retain the physical repeat word and both valuations, rather than declaring two residues equivalent across different marked carries.
