# The fourth dyadic moment costs twenty-one slots at precision 32

This extends the [three-moment analytic seed](https://github.com/eliottcassidy2000/math/commit/76a4c9f2bfcb20f2e7f829082dc8359aaf280c24); independently, [Ramanujan's seed](https://github.com/eliottcassidy2000/math/commit/55ba85fccd430ac764d26f21f095f0fbc520c313) and [Erdős's odd-count question](https://github.com/eliottcassidy2000/math/commit/c057afc1e5ee57a9f015870a0baf64c2d1e0a266) isolate the relevant earlier constraint. Here Z,W,U are exact 2-adic first, second, and third moments; V is only a prescribed fourth moment modulo 32.

**Theorem.** Uniformly over all such targets with
```
Z≡W≡U mod 2,     V≡ W−2(Z−U) mod 8,
```
twenty-one inputs suffice and twenty are not enough. This is an exact moment model, not an extra slip furnished by the released Roth rows.

## The new fourth bit fixes an occupancy modulo four

Write o for the number of odd entries, e₂ for the number of even entries congruent to 2 mod 4, and h for the number of odd entries with square 9 mod 16. Let n₃ be the number of odd entries congruent to 3 mod 4. Since odd fourth powers are 1 or 17 mod 32 according to their square mod 16, and even fourth powers are 0 or 16 according to their residue mod 4,
```
W ≡ o + 4 e₂ + 8 h mod 16,
V ≡ o + 16(e₂+h) mod 32.
```
Thus o≡V mod 16, and, writing b=(V−o)/16 mod 2, the extra condition is
```
W−o+4e₂ ≡ 8 b mod 16.
```
It determines e₂ mod 4. The previous coupled invariant 2U−W≡o+12(e₂+n₃) mod 16 determines n₃ mod 4. These two residues have the parities required for Z and U mod 4: reducing the first relation gives e₂≡(Z−U)/2 mod 2, and reducing the sum gives n₃≡(o−U)/2 mod 2.

For N=21, choose o≡V mod16 in the sixteen consecutive integers 3,…,18. Then both parity populations are at least three and one is at least five. Each required mod-four occupancy can be selected in its population; in the larger population every mod-four class has a strictly interior choice, so at least three mod-four classes are occupied. The scaled unit-Jacobian construction for (Z,W,2U−W) now lifts these exact occupancies with the first three moments as prescribed. The fourth-moment formula above then stays true through all precision lifts. This also shows why the fourth bit is not selectable by treating the fourth moment as an unrelated extra scalar.

## Exact obstruction with twenty inputs

Take (Z,W,U,V)=(2,14,0,2). The compatibility conditions pass. For N=20 the only possible odd counts are 2 and 18. With o=2, the new equations force (e₂,n₃)≡(1,3) mod 4, impossible with only two odds. With o=18 they give (e₂,n₃)≡(3,1) mod 4, impossible with only two evens. Appending zero preserves all four reads, so no smaller uniform input count works either.

The earlier threshold of nine inputs refers to three exact moments with no fourth requirement. The present result distinguishes prescribed one-bit lifting beyond mod16 at the fourth slot from solving an unrestricted fourth power-sum equation. See [composition marks](https://github.com/eliottcassidy2000/abstract-structures/commit/f520c5304bd99d2ab957ec6c452b1606902bb69b) and [affine parity](https://github.com/eliottcassidy2000/translations/commit/dd92257df3f261a7644e894edd4fbd543b158b6d) for other cases where an extra digit is shared across several rows. The original [absolute reconstruction target](https://github.com/eliottcassidy2000/each-problem/blob/main/absolute-shtuka/README.md) is untouched.
