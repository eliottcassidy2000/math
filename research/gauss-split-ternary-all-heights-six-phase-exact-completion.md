# The split ternary ordinary tower has an exact six-phase clock at every height

In the p=3,e=1 split perfect-rotation family, with the seed at rung zero, the first complete rung C(T) is
```
C(1..6) = 5, 5, 7, 8, 9, 9.
For odd T≥7:                   C(T)=T+5.
For even T≥8, T≡4 mod 6:       C(T)=T+4.
For all other even T≥8:        C(T)=T+3.
```
The first centerless rung for T≥2 is T+2 if T is even and T+3 if T is odd. This explains the repeated drops in the [initial exact table](gauss-split-ternary-first-complete-heights-eight-through-thirteen.md), and agrees with [Lagrange's height 14](https://github.com/eliottcassidy2000/math/blob/cffc02c89b4ccb85761ab45e9977814f117fa9db/research/lagrange-split-ternary-heights-eight-through-fourteen.md). This is not the e=2 arbitrary binary-carry clock: here each live species is deposited exactly three times, and its one completed swap changes the next species.

## Input and allowed ordinary operations

From the [corrected starting calculation](https://github.com/eliottcassidy2000/math/blob/45a18891ebc8d994bd7792a3cdde2450c6e9861e/research/heraclitus-perfect-rotation-split-ternary-first-complete-rung-five.md), set E_d=C₂^d and z_a=C_(3^a). At T≥2, rung 3 is J×E₄×z_(T−2), where J is complete and J_ab=C₂³. For a stage with split center E_d×z_a and centerless complement K, the actual Aut reads the binary character count b of the **input** K. A rank-one E₁ creates central E_b; rank d≥2 creates the one-axis B_(d,b). A live odd cyclic entry z_a contributes one binary bit beside that output and becomes z_(a−1). J, finished factors, and each described unfinished factor have no 3-primary abelianization, so there is no odd Hom term. The preexisting changes of K act trivially on its input abelianization in the states below: the only noninner moves are completing a perfect B factor or interchanging two equal perfect factors, whose characters are both zero. Complete factors act by inners.

For b≥3 put B_b=B_(b+1,b), F_b its ordinary completion, and W_b=F_b²⋊C₂ with the swap. The rectangle has no axis flip. F_b is perfect and complete, including b=3 (natural rank four on the acting side; the two-axis cocycle vanishes by restriction to that side). For b≥4 the [uniform transvection proof](gauss-split-ternary-first-complete-heights-eight-through-thirteen.md) handles all natural dimensions. W_b is complete with abelianization C₂, by restriction to its characteristic centerless perfect residual F_b². It is directly indecomposable because the swapping action is transitive on the factors of that residual. The rectangle F_b and the unfinished B_b are also directly indecomposable, by their faithful irreducible translation module or by the simple one-axis quotient.

## The six-phase live schedule

Suppress J and the parked pairs W_j×F_j for every 3≤j<b. Those factors are finished and supply exactly one binary character each, so the input rank in the first five rows below is b. Suppress the current z_a but retain the binary factor.

| Phase | Rung | Binary factor and current centerless species |
|---|---:|:---|
| 0 | 3+6(b−3) | E_(b+1) |
| 1 | previous +1 | B_b × E₁ |
| 2 | previous +1 | F_b × E_(b+1) |
| 3 | previous +1 | F_b × B_b × E₁ |
| 4 | previous +1 | F_b² × E_(b+1) |
| 5 | previous +1 | W_b × B_b × E₁ |

Whenever the input odd rail is still live, each row advances as displayed. At phase 4 the input F_b² is perfect: its swap appears in the output, but does not feed the bank being made on this same step. At phase 5, W_b is already present and its one character **does** feed the next central output. The third copy becomes F_b independently and parks beside W_b; the next phase 0 has E_(b+2), now with read rank b+1. This is why the recurrence never creates two equal nonperfect input factors, nor two equal swapped factors. Distinct parked species separate by their simple quotient ranks together with multiplicity of those ranks (single vs doubled perfect residual); J has its distinct large core. Within the current species only the explicitly displayed equal pair can exchange. This establishes the ordinary product computations inductively, without assuming a product decomposition remains marked.

## Stop the odd rail at rung n=T+1

For T≥2 exactly T−2 odd decrements are needed, so the rail reaches zero at n=T+1; the binary output at that rung is still the listed phase because the input to its last decrement was live.

* Phase 0: E_(b+1) makes B_b and then F_b, so completion is n+2.
* Phase 2: the new B_b becomes equal to the old F_b one step later, and the swap enters only on the next step. This gives n+3.
* Phase 4: the new B_b is made using the pre-swap read; on the same step the old pair becomes W_b. One further step completes B_b to a separate F_b. This gives n+2.
* Phases 1, 3, 5 with b≥4 when the square is formed: E₁ first makes central E_b', where b' is the current read rank (b+1 in phase 5 and b in the other cases). Its next step makes the square B_(b',b'); then the independent second axis enters, then transpose. Thus n+4. The read rank does not change before this square is launched: at phase 3 the two rectangles have only just become equal, and the swap has not yet entered; phase 5 already includes the swap.

The only exceptional square has b'=3 (T=3,5). The nonsplit natural cocycle extension distinguishes the axes and removes the final flip, by the [explicit small-rank proof](https://github.com/eliottcassidy2000/math/blob/45a18891ebc8d994bd7792a3cdde2450c6e9861e/research/heraclitus-perfect-rotation-split-ternary-first-complete-rung-five.md). T=1 uses its separate rung-3 start. A square terminal has repeated equal ranks inside its two-axis residual, distinguishing it from every parked rectangle and parked rectangular swap; simultaneous terminal moves on distinct factors cause no extra lag. Before every stated completion the center, missing second axis, missing flip, or missing whole-factor swap gives an actual noninner obstruction.

The rule encodes timing using the full source/target geometry, not only the center order. A real W_b deposition changes the number of named input characters, and a neighbor with one more odd step can avoid a final square flip.


## The terminal composition factors recover the entire initial height

Remove the known constant composition-factor multiset contributed by J. For T≥2 write T=2+6(b−3)+j with 0≤j≤5. The largest remaining simple linear rank is b+1. The multiplicities at ranks b and b+1 contributed by the **unparked** terminal part are exactly
```
phase j     0      1      2      3      4      5
pair     (1,1)  (3,1)  (2,2)  (4,2)  (3,3)  (3,5)
```
Indeed the unparked terminal groups are respectively F_b, F_b×S_b, W_b, W_b×S_b, W_b×F_b, and W_b×F_b×S_(b+1). Here S_d is the finished square, with two GL_d(2) simple factors; the exceptional rank-three carry also has two copies of GL_3(2) despite lacking the flip. The parked factors contribute three additional copies at rank b when b≥4, and zero at rank b+1 (each prior W_j×F_j contributes three at ranks j and j+1). Thus the largest rank recovers b, and subtracting the known parked contribution from the top two multiplicities recovers j by the table. T=1 is the only endpoint whose largest rank is three. GL_d(2) is simple for d≥3 and its order is strictly increasing, so these labels are intrinsic. Even when neighboring heights have the same first complete rung, their terminal groups are nonisomorphic; the coarse Jordan–Hölder ledger alone distinguishes all heights.
