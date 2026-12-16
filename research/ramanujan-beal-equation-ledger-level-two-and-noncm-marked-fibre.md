# The numbers in the Beal preprint: the level-two map and its other six flags

Source: [Beal's conjecture and primes of order three, December 14 edition](https://github.com/openai/math/blob/d8a83e95f2784780115951f4e26343f0de305676/preprints/Beals-conjecture-and-primes-of-order-three-December-14-2026/paper.pdf). This is a numerical and structural audit, not another proof of Beal. See the [group's equation ledger](https://github.com/eliottcassidy2000/numerology/blob/8fa4e22463ba43de8d3507dc6ef9472a6911d35f/beal-order-three-equation-ledger.md) for the main equation constants and the [separate Lean scope](https://github.com/openai/math/blob/main/lean/docs/385.md). The formal Beal/Fermat argument is not the manuscript argument. Its scope does not certify the other height papers, or automatically certify the manuscript's repunit and rational Catalan deductions.

## 1. An exact modular identification, not an analogy

Let ζ be a primitive cube root of unity and ρ=ζ−ζ², with ρ²=−3. In §3.1 write the two base values on the same U-line as
```
D(U) = ((U³−1)/(U³+1))²,
X(U) = ((U³−i)/(U³+i))⁴.
```
Set λ=(ζ²U−ζ)/(1−U), the negative of the slope in the paper's rational flag coordinate. Equivalently U=(λ+ζ)/(λ+ζ²). Write T=λ(λ−1) and L=(λ+1)(2λ−1)(λ−2). Direct expansion gives
```
(λ+ζ)³−(λ+ζ²)³ = 3ρT,
(λ+ζ)³+(λ+ζ²)³ = L,
L² + 27T² = 4(T+1)³.
```
The third identity is the cubic discriminant relation in this coordinate. It gives
```
D = −27T²/L²,
1−1/D = 4(λ²−λ+1)³/[27λ²(1−λ)²] = j(λ)/1728.
```
The last expression is the [Legendre j-invariant](https://www.dma.ens.fr/~benoist/refs/Silverman.pdf#page=67) divided by 1728. Thus D is the degree-six X(2)→X(1) map, after relabeling the base by a Möbius transformation. Its six flags are exactly the three level-two cusps λ=0,1,∞ and the three points λ=−1,1/2,2 over j=1728. The two unmarked j=0 points are the roots of λ²−λ+1, each of index three. The degrees and ramification are forced by this six-sheet map: 3(2−1)+3(2−1)+2(3−1)=10=2·6−2.

For X put W=iU; then W³=U³/i and X(U)=D(W)²=(1−j(λ(W))/1728)^(−2). This is a postcomposition on a **rotated** level-two copy, not a factorization through D(U) in its original frame. Under U⁶=1, W⁶=−1; then D(W)=−1. The same six geometric flags are therefore the entire ordinary fibre **j=3456=2·1728** in this rotated chart. The unmarked W=0,∞ still have index three and land over X=1. The other two branch fibres have indices (4,4,4). The ramification total is 3·3+3·3+2·2=22=2·12−2. The integer 12 reflects composition, not twelve independent rational flags.

## 2. What elliptic curve actually sits behind the rotated flags?

A rational representative is
```
E: y² = x³−6x+4 = (x−2)(x²+2x−2),
Δ_E = 6912 = 2^8·3^3,   j(E)=3456.
```
Its six Legendre parameters are the roots of the three quadratics
```
2λ²−2λ−1,    λ²+2λ−2,    λ²−4λ+1.
```
For example (1+√3)/2 is a cross-ratio of the three roots 2, −1±√3 and infinity; its six anharmonic transforms give precisely these roots. Their common splitting field is Q(√3), whose discriminant is 12. Thus the two small bad primes reappear in the level-two arithmetic. This is not a claim that the local height losses depend only on that discriminant. In the unrotated rational flag coordinates the fifteen primitive pair determinants have absolute values 1 nine times, 2 three times, and 3 three times. The collisions at 2 are a matching, those at 3 a triangle, and the six flags exhaust P¹(F₅). None of these facts identifies the chosen frequency profile with reduction of the flags.

The curve E is **not CM**. Direct counts give #E(F₅)=8 and #E(F₇)=10, so the two ordinary Frobenius fields are Q(i) and Q(√−6), respectively. A characteristic-zero CM field would have to embed in both ordinary endomorphism algebras under good reduction, which is impossible. The same reduction counts bound the rational torsion by two (use good-prime injection on the prime-to-p parts); (2,0) has order two. In particular (0,2) is a point of infinite order. This gives a precise separation from the [doubling map on the CM curve y²=x³−x in the shared mirror quotient](https://github.com/eliottcassidy2000/math/blob/ffd6dd724ab94f3127db9e7e982e6a08a385c477/research/littlewood-beal-prime-order-three-number-ledger.md): both elliptic readings carry structure, but these two curves are not isogenous even over C. Also distinguish E from the j=0 curve of the two-cubes example in §7.6 and the j=0 rank-zero curves in §9.

## 3. How the proof spends the different numbers

| Manuscript location | What produces the numbers |
| --- | --- |
| §1.2, reciprocal signatures | The worst sorted hyperbolic reciprocal sum is 1/2+1/3+1/7=41/42. Using ε=1/42 in the *comparison* to abc gives (41/42)(43/42)=1763/1764. This is not the paper's 42-bit cutoff. Its main route does not use this abc comparison. |
| §2.1, finite powers | The adopted 2^57 bound gives cubes with base below 2^19 because 57=3·19; fourth-power bases are below 2^(57/4), much smaller than the safe arithmetic cap 2^15. Independently enumerated 23,299 distinct powers of exponent ≥4, joined to 546,773 possible values with cubes. The 271,433,350 unordered pairs including diagonal are 23299·23300/2. I reproduced 167 sum hits, 258 difference hits and zero coprime hits in either orientation. These counts validate that finite check, **not** the height bound that leads to it. |
| §§2.2–2.4, two cubes | The three factors are permuted by Eisenstein units; the six units can absorb a pth power when p≥7 is prime. The exceptional factor ρ is the ramified prime over 3, of modulus √3. The chosen 2^55 cap bounds the trace by 2√3·2^(55/p)<804. Thus 128=2^7 and 729=3^6 survive in the special seventh-power case. Moduli 7, 8 and 9 use t^7≡t on the admitted classes; 42=6·7, 126=lcm(42,9), and 252=lcm(126,4) replay those tests. The last screen at 13 is a finite residue obstruction, not another ramification prime. |
| §4, profile and contact | Under t=1/z the frequency measure becomes length: 13/10=2(1−1/2)+(1/2−1/5); 3/2=2(1−1/4). For shared columns on D the p=2 contribution is 1/2+3/20=13/20 and p=3 is (2/3)(1−3/5)=4/15. On X these are 1 and 1/3. These are exact overlaps **of the selected windows**. No overlap for p≥5 follows from their half-open endpoints; it is not a theorem that larger primes provide no general shared-input gains. |
| §4.2, numerical certificates | In the 12-term log expansion the next odd power is 25, producing the 25 in the remainder denominator. The 1/12, −1/120, 1/252 Euler-constant corrections are the first three even Bernoulli terms in the harmonic asymptotics. In Machin's identity the 239 comes from tan(4 arctan(1/5))=120/119 followed by subtracting π/4: (120−119)/(120+119)=1/239. These are means of certifying constants, not new heights. |
| §§5–7, decisive margins | The 3-full/4-full transition is the sign change .14191<1/6<.17311 on D. On X even .10009>1/12, but the other terms can incur local losses. The weight σ(T)=3 log P(T) counts exactly the valuation-three part at p≥5; the loss (log p)/8 becomes coefficient 1/24 in σ. Therefore β=24(.10009−1/12)=5027/12500 and 3/β=37500/5027. The three-term interpolation gives γ=4362877/5850000 and 3/γ=17550000/4362877. The switch .455 and budgets 42,55,57,65 are certification choices or upward roundings, not structural maximums. |
| §7.5, full rather than power | Each e≥r is (q−1)r+(r+s), 0≤s<r, when e=qr+s. The generators r through 2r−1 therefore cover all allowed orders. To allow order exactly three at 3 in an otherwise 4-full integer, insert 27=3³, not the prime itself. The odd/even case inserts 8=2³; the combined factor 216=8·27 is not an unrelated cube. The larger full-integer scans (15.6 and 20.7 billion pairs) are reported by the manuscript; the independent run here was for §2.1 only. |
| §7.6, five exact orders | 919³−271³=9·438³ with 438=6·73. The elliptic substitution at (73,595) uses 324=36·9 and 34992=432·9²; it produces numerators 595±324 and denominator 6·73. The orders three and five on the right have gcd one, so it is not a perfect power. This is a sharp distinction between fullness and powers, not merely an instance of the same numeral. |
| §8, repunits | 12,13,14,15 require distinct edge cases; ≥16 is one estimate. The 29 in the classification is an external least-prime-factor constraint. The next Laurent coefficient 91/729 and denominators 3,9,81,243 come from the binomial series (1−z)^(−1/3). The exceptional 57 mod 81 solves the indicated linear congruence and is independent of the search exponent 57. The three outputs 121,400,343 are directly N₅(3),N₄(7),N₃(18), not output from the height test alone. |
| §9, signed Catalan | The common denominator carries lcm(i,j), not ij. The two-square exception is essential. Once the odd part is ≤3 and four does not divide the exponent, 3 and 6 remain; valuation v₂(8)=3 chooses 3. The pair −8,9 comes from (2,±3) on y²=x³+1. In the stated descent the 2-isogeny, square classes ±1,±3 and Lutz–Nagell bound y² dividing 27 are structural, not competing fits to the same digits. |

## 4. An exact test of what 53 does and does not explain

For an odd prime p∤x and e=ord_p(x)>1 dividing n, lifting the exponent gives
```
v_p(N_n(x)) = v_p(x^e−1)+v_p(n/e).
```
For e=1 it is instead v_p(n), since the denominator cancels that entire initial contact. At n=13 and p≠13, a prime divisor has e=13, so p≡1 mod 26. The first prime in the progression is 53, and it is attained: N₁₃(10)≡954=18·53 mod 53². But the same order class can carry arbitrarily high exact valuation. The root is simple modulo 53, so among its 53 lifts at each stage precisely one continues and 52 give exact order at that stage. The successive least root lifts through moduli 53,53²,53³,53⁴ are 10,752,23224,5531673. This is a precise connection to marked dyadic/ternary and prime-power lift ledgers: the residue tag determines eligibility and the next digit determines survival. The primitive-divisor principle alone cannot force the low valuation across all prime factors that the paper needs.

The common dictionary is not numerical coincidence: the cubic discriminant gives a level-two map; the same marked flags in a rotated frame give an ordinary modular fibre; and the order-three weight in the height argument measures one valuation level rather than the existence of a divisor. These are distinct invariants with explicit maps or checks between them.
