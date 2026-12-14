# Arbitrary auxiliary characters at unbounded visible and auxiliary depths

[Euler’s one-prime ledger](https://github.com/eliottcassidy2000/abstract-structures/commit/166b71cba27694165473c26684bb445776c11873) fixes visible depth first. The [finite shared separator](https://github.com/eliottcassidy2000/math/commit/8eb9c0475d21ac727db3162616c6d158f206c2bb) permits all independent auxiliary depths at that fixed visible depth. The quadratic-marker construction also admits a different strengthening: **arbitrary auxiliary characters at the original markers, simultaneously for every visible and auxiliary depth**. Keep just one prime marker per visible port and make its valuation odd in that port.

## A symmetric enlargement of the existing mark

Let a_i=A+h_i be the positive ports from the [fixed-center marker construction](https://github.com/eliottcassidy2000/math/commit/7c9ea611145524b632fcb93583b4099b877aaaad), with respective marker primes L_i. When choosing the center, strengthen A≡−h_i mod L_i to A≡−h_i+L_i mod L_i². Freshness makes these simultaneous with all other center conditions, and now \(v_{L_i}(a_i)=1\). More generally any odd valuation there suffices. For every visible pair i,j the existing marker bits satisfy
```
(a_j / L_i) = (a_i / L_j).
```

For each auxiliary prime b, prescribe **any** nonzero residue class at each L_i; in particular every one can be nonsquare. Require additionally b≡1 mod 8 and b≡1 modulo each other prime factor of the visible ports. These CRT constraints are independent, since the a_i are pairwise coprime and the L_i are distinct private factors. If additional probe constraints are wanted they must of course be compatible with these fixed residue classes. Dirichlet gives arbitrarily many such distinct b, chosen above the original missed residuals.

Mark b by the prime b itself, rather than by a fresh associated factor. The enlarged off-diagonal table is still symmetric:
- Visible–visible pairs use the old two-adic difference read.
- For a visible port a_i against an auxiliary b, reciprocity and the odd power of its private marker give \((a_i/b)=(L_i/b)=(b/L_i)\). This is the prescribed sign, not necessarily +1.
- For auxiliary pairs b,c, both are 1 mod 4, so \((b/c)=(c/b)\) **without any constraint on their mutual signs**.

Finally, the character of −1/2 is **negative** at a visible marker (5 mod 8) and **positive** at an auxiliary marker (1 mod 8). The test vector at the markers is therefore exactly the indicator of the visible sector.

## Separation with all powers free

A named direct product d uses nonnegative exponents of visible ports and auxiliary primes, with odd total exponent on the visible ports only. Suppose a second such product d′ equals 2d+1. The coprime atomic supports are disjoint. At markers on the left, d′ is 1, so the weighted symmetric cross bit is zero. At markers on the right, d is −1/2; summing over the odd exponents on the right gives exactly one because the visible total is odd and auxiliary marker bits there are zero. Symmetry identifies the two sums, a contradiction.

Thus for **one center and one fixed auxiliary bank**, the count remains
```
( ∏(e_i+1) − 1{all visible e_i even} ) · ∏(f_j+1)
```
for every combination of visible depths e and auxiliary depths f. In contrast to the [earlier silent-square bank](https://github.com/eliottcassidy2000/math/commit/089a00c4a65aca1452a99c4ccd8b99accf3c2f32), the auxiliary primes need not be square at even one original marker. In contrast to the finite separator, **no visible depth is chosen in advance**.

For a small arithmetic check, a visible atom 143=11·13 has marker 13 to odd valuation. The prime 353 is 1 mod 8 and 1 mod 11 but 2 mod 13, a nonsquare. Hence (143/353)=(353/13)=−1: the seam is genuinely negative yet symmetric. This is a marker example, not a claimed set of prime-input witnesses.

The two product lists give genuine divisor and companion rows as before whenever the specified atoms divide (P+1)/2 to the chosen depths. If a Dickson tuple is also retaining the least residual and upper misses, the new auxiliaries are chosen above all marked residuals and outside the progression primes. Only the powers of these fresh primes change in the input CRT; no new primality form is needed. The separation is unconditional, while coexistence with the prescribed prime-input pattern is still conditional.

**If a specific auxiliary residue modulo eight is prescribed.** The symmetry proof only needs b≡1 mod 4; it still holds for b≡5 mod 8. Such an auxiliary marker now gives a negative read of −1/2. To keep the right-hand sum odd, retain exactly the auxiliary vectors in which the sum of exponents on the 5-mod-8 primes is even. Among the auxiliary box this keeps \(\tfrac12(\prod_j(f_j+1)+\prod_{b_j\equiv1(8)}(f_j+1)\prod_{b_j\equiv5(8)}\mathbf1_{f_j\text{ even}})\) vectors. The same collision proof works on this filtered box, with no depth bound and no independence assumption on mutual signs. When all auxiliaries are 1 modulo eight the filter keeps everything, as stated above.
