# Pollock’s tetrahedral target on a marked FCC orbit

**Scope.** This is an exact local theorem with a positive-height fence, not a proof of [the five-tetrahedral conjecture](https://conjectures.io/problems/pollocksconjecture-pollock-tetrahedral). The unrestricted [two-piece modular theorem](https://github.com/eliottcassidy2000/math/blob/128297f1c74e3e7766466b14dd5a49d0d3f0dd00/research/pollock-moore-two-step-local-coverage-and-pell-diamonds.md) already eliminates ordinary congruence obstructions. Here the four pieces are constrained by the actual tetrahedral sign orbit from the [FCC sheet calculation](https://github.com/eliottcassidy2000/math/blob/9ef8e16453b64167f8b20f8d015127a5ed11bdf9/research/littlewood-fcc-parity-tournament-translation-budget.md), and the fifth is an independent index.

Put T(t)=(t³−t)/6, so the nonnegative centered indices t≥1 give the usual tetrahedral numbers with zero allowed. Fix odd A. Use four indices
```
A+x+y+z,  A+x−y−z,  A−x+y−z,  A−x−y+z.
```
Their sum is 4A, and the four sign changes are the even sign flips (Klein four). Mark the nonzero FCC class x,y odd and z even. The sum S of the four tetrahedral numbers is
```
S=4T(A)+4Y,    Y=A(x²+y²+z²)/2+xyz.
```
Both the quadratic part and the triple product survive the four-sheet average; no other cubic monomial does.

## Exact local tests for the quartet

Over the integers modulo M (allowing unrestricted signed deviations), the image of Y is exactly the residues satisfying:
* Y≡A modulo gcd(4,M).
* If 3∤A and 9 divides M, Y is not divisible by 3 without also being divisible by 9.

The second gate is invisible if M has only one factor of 3. There are no other gates.

**At 2.** The two odd squares equal 1 modulo 8. If z≡2 mod 4 its square contributes 2A to Y modulo 4 and xyz contributes 2, which cancel; if z≡0 mod 4 both contributions vanish. Conversely take y=1,z=0 and x=1+4u, yielding Y=A+4A(u+2u²). The last polynomial after removing 4 permutes the two-adic residues, since it is a unit times u mod 2 with odd derivative.

**At 3.** If A is divisible by 3, fixing x=y=1 gives the product law Y≡z mod 3 with derivative 1 mod 3. Otherwise every nonzero triple mod 3 gives nonzero Y: with one or two nonzero coordinates the quadratic part is nonzero, and with three the quadratic part vanishes but the product does not. Every nonzero Y has a smooth solution already using one or two nonzero coordinates. If all coordinates are divisible by 3, divide the value by 9 and substitute x=3u,y=3v,z=3w. The contracted polynomial is A(u²+v²+w²)/2+3uvw, whose every value mod 3 has a nonzero and hence smooth solution (use three units for zero).

**At p≥5.** If p divides A, use x=y=1 and vary z. Otherwise choose x avoiding ±A and the at most two roots of x²=2Y/A. The equation for y,z becomes a nondegenerate binary quadratic form with a nonzero right side. It represents every nonzero value, by the product form in the split case or the norm from the quadratic field in the nonsplit case. The solution is smooth. Hensel and CRT combine the choices of x,y,z, preserving the marked binary sheet. This proves sufficiency. Exact enumerations of 1,218 target residues for six odd centers and eleven small moduli agree.

## The fifth slot removes both local obstructions, not the positivity barrier

Choose B=6u. Then T(B)=36u³−u permutes modulo 16 and modulo 3 (at 2, the derivative is a unit). For any target N choose u in 1,…,48 so that T(B)≡N−4T(A)−4A mod 16 and T(B)≡N−4T(A)−4 mod 3. Then Y=(N−T(B)−4T(A))/4 is integral, Y≡A mod 4, and Y≡1 mod 3. Thus for any M the two local gates can both be met with a bounded fifth index. For actual nonnegative indices in this *modular representation*, choose A odd with A>3 lcm(4,M)/2 and use centered representatives for the three deviations modulo lcm(4,M); all four indices then stay ≥1. This permits A to grow with the modulus and does not constrain the sum as an integer.

There is a concrete lower height fence. In an exact positive representation with this quartet, each centered index is ≥1 and their total is 4A, so their tetrahedral sum is at most T(4A−3). Indeed moving one unit from a smaller index >1 to the largest one increases the sum, since successive tetrahedral increments are increasing. Take N halfway between T(j) and T(j+1), rounding down. The fifth value cannot exceed T(j), so the quartet needs a sum at least floor((T(j+1)−T(j))/2) ≍ j². Consequently such targets require A ≫ N^(2/9), regardless of local solvability. The open step is **uniform positive integer lifting with controlled height**, not another parity check.
