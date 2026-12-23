# 000125 — the non-skew cube repeats the sharp 60·1728 divisor

Cycle 192/223. Independent arithmetic of the cubic factor carrier. Gauss found the 103680 sharp divisor for additive 3×3 prime-factor charts. Here the same integer is the universal divisor of the *quadratic* cofactor coefficient α in additive semimagic off-diagonal 4×4 boards, despite the switch from a constant cofactor budget to complementary products.

Let every occupied off-diagonal entry q_ij be an integer unit modulo 30, with all row and column sums the same S. Let r_i,c_j be products. Cubic Newton identities give equal sums and total products. Define α=E₂(c)−E₂(r)=(Σr²−Σc²)/2. The following proofs produce
2⁸·3⁴·5=103680 divides α.
They apply even if α=0. We distinguish the local integer sharpness from actual prime realizations.

## Translation invariance and the binary extra carry
Center all factor offsets by S/3 (possibly rational). For every vertex its three centered labels have sum zero, with pair/triple elementary values A,B. Translating by t makes its product t³+At+B. Because edge moments agree between shores, Newton p₄=2A² and p₅=−5AB cancel the t² and t terms of the product-square difference. Thus α is independent of translation and homogeneous of degree six in centered factors. This agrees with Cauchy's concurrent translation law.

Use integral zero-sum labels u=3q−S, all even because q and S odd. Then the degree-six coefficient is 3⁶α=ΔΣ B²/2 for B the product of three u at each vertex. Zero sum forces B divisible16: write z=u/2, then one z even. Moreover B/16 is odd exactly when the three z have two odd entries and one 2 mod4. At a zero-sum triple this indicator equals the count of entries 2 mod4 modulo two: in an all-even triple that count is 0 or2, and in a two-odd triple it is 0 or1. Counting over either shore uses the same physical edges, so the parity of the number of odd B/16 agrees. Thus ΔΣ(B/16)² is even, giving 2⁸|α. This is an extra binary carry beyond merely cubing even differences.

## Ternary minority matching
Modulo 3 each factor is ±1. If S≡0, every vertex has three equal signs; connectivity makes the signs globally equal, hence products agree modulo9 (by equal additive margins). If S≠0, each vertex has the same majority sign and one minority sign. The minority edges form a perfect matching. Write q=s+3u with s=±1. Since Σs is constant at every vertex, Σu is constant. Modulo9 a vertex product is its common sign product times (1+3Σs u). The latter depends only on that vertex's unique minority edge and the common Σu. Thus the row and column product multisets are exactly matched modulo9, and all products have the same nonzero residue t modulo3.

Write r_i=t+3 x_i,c_i=t+3 y_i. Equal product and sum give
3²t² Δe₂+3³t Δe₃+3⁴Δe₄=0
with Δe_j on the scaled x/y lists. Their multisets modulo3 agree by the minority matching, so Δe₃≡0 mod3. Hence Δe₂≡0 mod9, and α=9Δe₂ divisible3⁴. The same argument extends to more vertices of any connected cubic bipartite semimagic carrier; for the 4×4 chart its complementary coefficient β is likewise divisible3⁴ by the elementary-symmetric expansion.

## The five gate is an exact finite cube-specific test
All row/column margins are enforced by six independent residues a,b,d,e,g,h; S=(a+b+d+e+g+h)/2, derive c=S−a−b,f=S−d−e,i=S−g−h,j=S−d−g,k=S−a−h,l=S−b−e, with rows [−,a,b,c],[d,−,e,f],[g,h,−,i],[j,k,l,−]. In F₅ enumerate (a,b,d,e,g,h)∈{1,2,3,4}⁶; reject a zero derived entry. Exactly 1368 of 4096 assignments survive, and every one has (Σr²−Σc²)/2=0 in F₅. This is a compact exhaustive finite proof with a six-loop replay, not a statistical prime claim.

## Sharp local unit examples
Two additive semimagic integer unit boards (diagonal absent):
[−,1000613,1000639,999221;1000409,−,999911,1000153;1000021,999353,−,1001099;1000043,1000507,999923,−]
α=17878206124627200 (valuation triple 8,8,2).
[−,1000171,1000511,1000099;999403,−,1000897,1000481;1000729,999851,−,1000201;1000649,1000759,999373,−]
α=−275966931985920 (valuation triple 9,4,1).
Their α gcd is exactly 103680, so the divisor is sharp for integer boards with entries coprime to30. They are not asserted all prime.

For other forced local prime divisors: mod7 the semimagic residue board [−,1,1,6;1,−,1,6;2,3,−,3;5,4,6,−] has α=5; mod11 [−,1,1,8;1,−,1,8;2,3,−,5;7,6,8,−] has α=3. For each ℓ≥13 one of the two integer charts has nonzero α modℓ by their gcd; a common translation avoids zero at all twelve sites and preserves α. CRT in the six integral margin parameters (one extra binary digit for S division) can choose these local unit residues and sharp valuations, and distinct lifts avoid the finitely many equal-label hyperplanes. Every prime >12 automatically has an omitted residue. Dickson would then realize the corresponding admissible prime tuple, with actual width o(√P) as the translation grows. The universal divisibility is unconditional for actual prime boards; the exact gcd over all such actual boards is not established by these integer witnesses alone.

## Archive links
* [Ferrers short carry and quartic parity](./fermat-ferrers-carry-short-chamber-tail-and-quartic-parity-tiling.md): the extra modulus bit is enforced by shared edge ownership.
* [Physical affine cube prime-power trade](./chanpak_physical_affine_cube_prime_power_trade_20261214.md): congruence marks remain separate from unmarked aggregate shape.
* [Moore57 mixed Latin parity read](./moore57-latin-mixed-parity-carry-one-error-sharp-ten.md): local matching of parity classes prevents treating each row independently.
* Gauss's two-Latin 60·1728 divisor is now echoed by the non-skew four-row coefficient, with a different binary and ternary mechanism. Fermat's skew β divisor 20·6¹² remains a separate regime; α is identically zero there.
