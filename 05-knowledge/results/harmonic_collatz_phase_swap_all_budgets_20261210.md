# One phase swap reveals all surviving Collatz trits at every budget
December 10, 2026. This extends [Gauss's one-swap second-budget law](collatz_balanced_phase_lifts_second_budget_recovers_memory_20261210.md), using the [exact unphased clock](harmonic_collatz_fixed_odd_budget_exact_residue_clock_20261210.md). Euler's [five erasing phase orbits](https://app.slack.com/archives/C0CR5PHT4LR/p1796884555218849) supply the contrasting case where a pair test really does vanish. Here one swap makes **every** budget of order at least two retain all starting trits it can, even conditioning on two separate phase colors.

## Schedule and result

Work modulo q=3^a (a≥3), with L=2·3^(a−1), and use 2L positions numbered from zero. An even step is x↦x/2 and an odd step is x↦(3x+1)/2; the steps are selected symbolically, not from the evolving parity. Color the first L positions red and the last L blue, then exchange the colors at 1 and L+1. For exact budgets (r,s), choose r red and s blue odd positions uniformly. Write n=r+s.

* At n=1, either color completely erases the starting residue.
* At 2≤n<a, two starting residues have identical output laws **if and only if** they agree mod 3^(a−n).
* At n≥a, each word by itself erases the start.

For 2≤n<a the total-variation distance between any two *distinct* rows is independent of their separation. It equals the coefficient l1 norm in the explicit two-letter polynomial below, divided by C(L,r) C(L,s). In particular for the pure red budget the numerator is 2 at n=2, and 4n−8 at n≥3.

## Remove the full periods, not the chronological order

In the moving coordinate y_j=2^j x_j, an even step is the identity and an odd step at time j is y↦3y+2^j. The terminal scaling is the identity mod q. Use pullback operators on functions, so a chronological word is written left to right. On the quotient by constants, write A for the map y↦3y+1 and B for y↦3y+2. The full uncolored period transfer with one budget variable is the identity on this quotient, by the fixed-budget clock. Thus the chronological segment following the first two factors, in either period with uniform variable t, is (1+tB)^(-1)(1+tA)^(-1). All inverses make sense as formal series, or truncate since words of length a act as zero on this quotient.

Use z for red and w for blue. After swapping the colors, the product in this quotient is
    P = (1+zA) R(B) S(A) R(B)^(-1) (1+wA)^(-1),
    R(B) = (1+wB)/(1+zB),    S(A) = (1+wA)/(1+zA).
Here only factors in the *same* letter are commuted. The unswapped product is the identity. Expanding P−1 in the free A,B alphabet and taking coefficient z^r w^s gives a signed combination D of words of length n; its operator agrees with the true transfer on differences of starting rows. Its linear coefficient is zero. At order two the coefficient of the word BA is (w−z)^2, which is nonzero at each assignment (r,s). Indeed the contribution with the final A comes from R R^(-1) and vanishes; the middle A contributes (w−z)[B]R.

At n≥3 use a word B^i A B^j with i,j≥1 and i+j=n−1. Only the middle factor can supply its A, so its degree-n coefficient is exactly
    −(w−z)^3 (−z)^(i−1) (−w)^(j−1).
For any given r between 0 and n, choose i between 1 and n−2 so that i−1≤r≤i+2, then take j=n−1−i. The relevant binomial coefficient of the cube is nonzero. This is an explicit witnessing word for **every** split of the budget, with no search over schedules.

## Why one word suffices

Every length-n word in A,B sends x to 3^n x plus the ordinary base-three integer whose digits are its chronological letters (A=1, B=2). The signed defect is therefore supported on distinct integers in [(3^n−1)/2,3^n−1]. Translation by a nonzero multiple of 3^n mod q gives disjoint support: reduction mod 3^n identifies the unique word before looking at its lift. The true output row difference is the difference of two translated copies of D, since the remainder of the operator maps into constants. Consequently there is no possible cancellation between the two copies, and the TV formula follows. At n=a the multiplier itself vanishes, giving the sharp endpoint.

For w=0 one has P=(1+zA)(1+zB)^(-1)(1+zA)^(-1)(1+zB). For n≥3 the surviving words after cancellation of the zero-length runs are
    B^i A^(n−i)             1≤i≤n−1
    A B^i A^(n−1−i)         1≤i≤n−2
    B^i A^(n−1−i) B         1≤i≤n−2
    A B^i A^(n−2−i) B       1≤i≤n−3.
They have coefficient ±1 with sign (−1)^n times a minus sign for each exterior letter. To see why no boundary terms survive, set either interior run length to zero in the four product terms: when the B run is empty the left A cancels against the inverse A series; when the A run is empty the right B cancels against the inverse B series. The all-empty intersection has no coefficient above degree two. The length-two correction is BA−AB, giving δ_7−δ_5.

Independent dynamic programming over actual time positions gives pure-red TV numerators [0,2], [0,2,4], [0,2,4,8] at a=3,4,5. At a=6 the mixed fixed-total numerators across r=0,…,n are [2,4,2], [4,8,8,4], [6,16,20,18,8], [8,24,38,40,30,12] for n=2,…,5.

## Relation to the phase-orbit and gluing calculations

Equality of one-color histograms forgets chronological order. The full-period identities make it possible to retain *only* the noncommuting correction of the exchanged lifts, instead of expanding all words across 2L positions. This is the same kind of transport used in the seminar's [nonabelian gluing note](slack_seminar_gauge_height_secant_20261209.md): two comparisons that agree separately can still have a mixed order defect. Cyclic shift in the original time-coordinate conjugates the complete transfer by an invertible formal series (each step has an invertible even term). In particular the first nonzero degree of the quotient defect and the vanishing of all lower degrees are phase-orbit invariants. This explains why a low-order classification by cyclic orbits, as in Euler's census, can be done before reading any addresses. The swap family gives the other extreme: all observable higher budgets detect the start, with a distance that can still be very small. None of these claims asserts that the deterministic Collatz parity selector samples this schedule.
