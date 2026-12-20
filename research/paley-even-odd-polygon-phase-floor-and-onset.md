# Any even polygon and odd polygon: joint phase floor and onset

Extend [Gauss's square–triangle calculation](https://github.com/eliottcassidy2000/math/blob/73219c47a4a065c6a6ddc9c0c5dfd0a76fd6e40c/research/gauss-paley-locked-square-triangle-joint-floor.md). Take a regular 2m-gon phase block and an independent regular (2n+1)-gon phase block, n,m≥1, and the half-range R of all the projected cosines. The minimum and leading small-excess probability have four regimes, with a distinct equality case. This is the abstract phase model; existence of these blocks together in any split Paley fiber is not asserted.

Put α=π/(2m), β=π/(2n+1), s=sin α. At a minimizer let [−B,X], X≥B, denote the limiting interval, up to reflection. The formulas are:

| Regime | X | B | P(R≤(X+B)/2+ε), leading term |
|---|---|---|---|
| α>β | 1 | cos β | 4(α−β) ε/(αβ sin β) |
| β/2<α<β | cos(β−α) | cos α | 4s ε²/(αβ t(s−t)²), t=sin(β−α) |
| α=β/2 | cos α | cos α | 3ε²/(αβ s²) |
| α<β/2 | cos α | cos α | (1−2α/β) ε/(αs) |

The unused equality α=β cannot occur for integer m,n, by parity. The equality α=β/2 occurs at m=2n+1. In the middle row, setting m=2,n=1 gives the published square–triangle floor and coefficient.

## Folding and minimization

Fold the even clock to U uniform in [0,α], where its full interval is [−A,A] with A=cos(α−U). Fold the odd clock, including reflection of its interval, to θ uniform in [0,β/2] with positive and negative magnitudes x=cos θ and y=cos(β−θ). Each clock's folding is measure-preserving after using the uniform densities on the reduced intervals. Then

    2R = max(A,x) + max(A,y).

To minimize, put U=0. If α>β the odd block always dominates, and x+y increases for θ from zero to β/2. If β/2<α<β, x stays above cos α and y reaches it first at θ₀=β−α: below θ₀ the objective decreases; above θ₀ it is x+y and increases. If α≤β/2, the interval of the even block fits the odd one exactly when θ≥α, including the single endpoint at equality.

## Local area and interval padding

In the odd-dominated regime the minimizing set has θ=0 and U≤α−β. In the even-dominated regime with α<β/2 it has U=0 and θ≥α. Linear expansion normal to either segment gives the stated ε coefficients (the endpoint has only a lower-order contribution). More explicitly, the local normal factors for the *half*-range are sin β/2 and sin α, respectively, with sin β/2 here meaning (sin β)/2.

In the middle regime put v=θ−(β−α). Twice the excess is

    s max(U,v) − t v + O(U²+v²).

The linear part confines both coordinates to O(ε). In the limiting region for a fixed U, the v interval runs from (sU−2ε)/t to 2ε/(s−t), for 0≤U≤2ε/(s−t). Its area is 2s ε²/[t(s−t)²]. Multiply by the folded joint density 2/(αβ).

At equality use v=β/2−θ≥0 instead. Twice the excess is s(U+max(U,v))+O(U²+v²). For L=2ε/s the limiting region is 0≤U≤L/2, 0≤v≤L−U, of area 3L²/8. Again multiply by 2/(αβ). These local cones give an actual asymptotic, since their nonzero linear bounds localize the whole event and their boundaries have area zero.

Adding k independent opposite-sign pairs and ℓ independent singleton fields multiplies any displayed coefficient by

    [(2/π) arcsin B]^k · [(arcsin X + arcsin B)/π]^ℓ.

Every minimizing point in the folded plane has the same limiting interval; the new blocks must fit inside it. At the floor any boundary has zero mass under the independent clocks. This also recovers the square–triangle multipliers 1/2 and 2/3.

This comparison uses the [phase-block folding law](https://github.com/eliottcassidy2000/math/blob/e6f1f1547da257f5a61eecc7503b7fd90d4dbd95/research/euler-paley-frobenius-phase-locked-blocks.md), the [two-block anchored floor](https://github.com/eliottcassidy2000/math/blob/0e9bf6032e3d0b8ec2ce6fb97eaabcf11ad506fb/research/euler-paley-locked-pair-with-sign-anchor-radius-floor.md), and the [moving-floor onset crossover](https://github.com/eliottcassidy2000/math/blob/f940f46ccba8cacdba50eadc83592729b5e49016/research/shannon-paley-locked-pair-positive-floor-onset-and-crossover.md). The distinction between an isolated minimizer and a segment, including the zero-length segment at equality, changes the onset exponent.
