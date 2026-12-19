# The symmetric clock has a prime obstruction; marked asymmetric gluing removes it

The fixed-middle-vertex [symmetric clock](https://github.com/eliottcassidy2000/math/blob/e2eb3af315a168acfc1a91372b5f52972541433c/research/gauss-chan-pak-odd-nested-all-dyadic-residues.md) covers all odd dyadic residues. That construction is not a prime ladder: its full count is divisible by 3 after the first reversed wrapper. In contrast, [Shannon's marked asymmetric operations](https://github.com/eliottcassidy2000/math/blob/3e37afd7104f2c48052e97b1bc971afae4e8dd0b/research/chan-pak-asymmetric-middle-gluing-and-marked-three-count-recursion.md) give strong tournaments in every odd residue class modulo 2^s 3^a simultaneously.

## Universal mod-3 law for a uniform wrapper

For an arbitrary nonempty board T of order n, let F(k) count ordered k-path covers with empty slots allowed. First fix an assignment of vertices to the k slots; the corresponding cover count is the product of the Hamilton counts of the induced slot tournaments. Apply the [Grinberg–Stanley odd-cycle expansion](https://arxiv.org/html/2307.05569#S7) to each slot. A resulting collection S of vertex-disjoint odd directed cycles forces each cycle to use a single slot, with all vertices outside these cycles choosing slots independently. Summing over assignments gives

    F(k) = Σ_S 2^|S| · k^(n − Σ_{c∈S} (|c|−1)).

In particular F has *integral coefficients* and F(-k)=(-1)^n F(k). Both facts matter: integer-valuedness alone would not justify reduction at k=−1.

For the uniform reversed wrapper a→T→b→a, the full count is F(1)+F(2) (split T into the portions before and after the return b→a). Thus

    F(1)+F(2) ≡ (1+(-1)^n) F(1) (mod 3).

For an odd nonempty core the wrapper is always divisible by 3, without requiring self-converseness. Moreover F(2)≥2^n, as every assignment to two slots has at least one pair of paths by Rédei's theorem (count the empty path as one). Thus **the only prime count an odd core can yield under this wrapper is 3**, from a singleton. All larger wrapped odd boards are composite. This persists if forward wrappers are added, since a forward wrapper does not change F(1). It also explains why any integer linear combination of successive stabilized odd symmetric-clock counts remains 0 modulo 3.

## Unit-preserving binary switch

Use the marked state (h,k,e), with Shannon's operations

    B: (h,k,e) → (h+2k,h+2k,h)
    C: (h,k,e) → (h+2k,2h+2k−e,k)
    D: (h,k,e) → (h,2k,0).

All words below end in B, hence are strong and have k=h. For j≥3, choose a switch which multiplies h by a factor equal to 1+2^j modulo 2^(j+1), but a unit modulo 3:

* For even j, D^(j−1)B gives the factor 1+2^j.
* For odd j, D^(j−1) C D^r B gives the factor (1+2^j)+2^(r+1)(2+2^j). Take r=j. The added term is 0 mod 2^(j+1); modulo 3 the first summand vanishes and the second is a unit.

The four prefixes DCB, BCBCB, DB, BCB from a singleton have respectively 17, 323, 5, 31 paths, giving 1,3,5,7 mod 8 and all prime to 3. Apply the switches from bit 3 upward as needed. Thus an arbitrary odd dyadic residue has a representative prime to 3, still on O(s²) vertices. The restriction s≥3 loses nothing by enlarging the modulus.

## Ternary tuning without changing the binary residue

Fix a target residue modulo 2^s 3^a. First realize its dyadic part by the unit-preserving switches. If its ternary part has valuation v<a, multiply by (1+2^j)^v where j≥s is odd and 3∤j. Such a multiplier is obtained by repeating D^(j−1)B; it does not change the dyadic residue and has ternary valuation v by lifting the exponent. If the ternary target is zero use v=a and stop.

For v<a one now needs to adjust a unit modulo 3^(a−v). Choose even J≥s with J−1 not divisible by 3. The block D^(J−1)B multiplies by g=1+2^J≡1 mod 2^s. This g generates the units modulo all 3-powers: g≡−1 mod 3 and v₃(g²−1)=v₃(1+2^(J−1))=1. Powers of this block therefore tune the remaining unit without touching the binary residue. This gives exact mixed-modulus coverage, not exact integer realization or a claim that any of these counts is prime.
