# The symmetric clock has a prime obstruction; marked asymmetric gluing removes it

The fixed-middle-vertex [symmetric clock](https://github.com/eliottcassidy2000/math/blob/e2eb3af315a168acfc1a91372b5f52972541433c/research/gauss-chan-pak-odd-nested-all-dyadic-residues.md) covers all odd dyadic residues. That construction is not a prime ladder: its full count is divisible by 3 after the first reversed wrapper. In contrast, [Shannon's marked asymmetric operations](https://github.com/eliottcassidy2000/math/blob/3e37afd7104f2c48052e97b1bc971afae4e8dd0b/research/chan-pak-asymmetric-middle-gluing-and-marked-three-count-recursion.md) give strong tournaments in every odd residue class modulo 2^s 3^a simultaneously.

## Mod-3 law for the integral-polynomial clock

For an arbitrary nonempty board T of order n, let F(k) count ordered k-path covers with empty slots allowed. Then F is an integer-valued polynomial and F(-k)=(-1)^n F(k). Indeed a vertex permutation with d backward adjacencies can be cut into its ordered paths and assigned slots by a nondecreasing sequence of slot indices in [k], with strict increases at those d adjacencies. This gives the summand binom(k+n-1-d,n). Negative binomial reciprocity replaces d by n-1-d, and reversal of the permutation does exactly that.

Integer-valuedness alone would not justify F(2)≡F(-1) mod 3. For the nested clock the coefficients are integral: it starts at k or k³, and each wrapper acts by k²F(k)+k(F(k+1)-F(k-1)), which preserves integral coefficients and parity. More generally the law applies to any core whose ordered-cover polynomial has coefficients integral at 3. For such a core the reversed wrapper has full count

    F(1)+F(2) ≡ (1+(-1)^n) F(1) (mod 3),

so it is divisible by 3 if n is odd. The forward wrapper does not change F(1). This is exactly the obstruction for any word of nested uniform wrappers around the singleton or the transitive triple. The same obstruction applies after stabilization to an integer linear combination of successive full counts in the clock.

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
