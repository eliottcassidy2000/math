# What the sixth vertex sees on the five quintic circuit bits

The 32 square-sum signatures have a field interpretation on the same elliptic curve that acquires twenty points. Its reduction at 2 sends all of \(X_1(11)(\mathbf Q(\zeta_{11})^+)\cong C_{25}\) bijectively to \(E(\mathbf F_{32})\). Label the five independent circuit bits by the five conjugates of \(\zeta_{11}+\zeta_{11}^{-1}\); the sixth root parity is recovered from the even–odd cut. The resulting field element is an abscissa on \(E\) exactly when a specified five-term tetrahedral trace is integral. The rank-zero torsion growth is a published input. The circuit, path-count, and trace selectors below are proved or finite-exact in the stated constructions. [Najman](https://arxiv.org/abs/1109.6278) · [Earlier circuit and necklace thresholds](../square_sum_fano_moore_trades_20261129/README.md)

## The same 32 inputs, four different readings

Start with the cyclically regular tournament on five vertices, in conjugate order. The sixth vertex beats the sites selected by its circuit mask. For \(b_j\) the number of crossing pairs at cyclic distance \(j\), the ordinary path count is \(15+5b_1+4b_2\). The default field coordinate in this table is the cyclotomic period basis. The torsion tournament in its last column starts with an invariant rule and switches the indicated members of one five-difference orbit. An individual difference switch in that column reverses 25 arcs.

| Mask up to complement | Number | Six-site paths | Integral tetrahedral trace | Abscissa on | Six-site classes inside the 25-point rule |
|---|---:|---:|---|---|---:|
| Empty | 2 | 15 | Yes | Original curve, base-field point | 21 |
| Singleton | 10 | 33 | No | Twist | 56 |
| Adjacent pair | 10 | 41 | No | Twist | 56 |
| Nonadjacent pair | 10 | 43 | Yes | Original curve, point of order 25 | 56 |

Thus every one of the twenty new points reduces above a mask in the last row, two points to each mask. Every one of the thirty nonconstant rules in this marked cube already contains **all** six-vertex tournaments. Exactly two arbitrary physical arc reversals also suffice to give full six-site coverage from the invariant 25-point tournament; there are 6,000 successful pairs. The unchanged tournament contains just 21 classes. [Field calculation and second basis](FIELD.md) · [Rules on the 25 points and full deck census](QUINTIC.md)

The counts of points have an elementary norm explanation. Write \(\pi=-1+i\) for the Frobenius root at 2. Then \(1-\pi^5=-3+4i\) and \(1+\pi^5=5-4i\) have norms 25 and 41. This is the 3–4–5 triangle in the computation itself. On the curve over any odd-degree extension \(\mathbf F_{2^m}\), the entire 5-primary subgroup is cyclic of order \(5^{1+v_5(m)}\). A different four-step law determines which Fermat primes split the real quintic. For a prime \(F_n\), splitting occurs exactly when \(n>0\) is divisible by four. At \(3,5,17,257\) the finite-field 5-primary groups grow from 5 to 25 across the first quintic extension. At 65537 they grow from 125 to 625. [Norms and odd-degree formula](FIELD.md) · [Fermat calculation and towers](POLLOCK.md)

## Pollock's integer trades choose Petersen edges

For the established five-summand equal-moment construction with prescribed gap \(h=uvw\), odd gaps give two five-leaf stars on twelve masks. For even gaps the non-loop transitions give two Petersen graphs on twenty masks. If eight divides the gap, the other twelve masks also acquire loops. Every ordered Petersen edge can be selected at any prescribed lower-height congruence class and any positive even gap. After a choice of torsion generator, the twenty vertices are the twenty nonrational points. Translation by one rational point gives the two pentagons, and an elliptic multiplication map gives their matching. The signed perfect matchings on six labels convert this to a dodecahedron on those very same twenty points. These are facts about particular integer trades, distinct from the field-trace construction in the table. The explicit Frobenius-equivariant coordinate change in FIELD.md turns the twelve odd-gap masks into exactly the original curve's admissible abscissas. [Integer parameters, congruence theorem and signed lift](POLLOCK.md)

## What changes at 29, 32 and 33

Under the original five-bit projection the first square-sum orders depend on what must be realized by a single choice.

| Requirement for the five bits | First order |
|---|---:|
| Every mask on a simple circuit; also each individual bit switch by a single circuit detour | 29 |
| Every mask on a spanning path, endpoints free | 31 |
| A family of simple circuits supporting every next bit request, indefinitely | 32 |
| One fixed simple circuit per mask respecting all 80 one-bit detours | 33 |
| Every mask on a spanning path with one endpoint fixed in advance | 34 |
| Every mask on a spanning necklace, even when all must use the edge 8–41 | 41 |
| Every mask on a spanning path with **both** endpoints fixed in advance | 41 |

At 32 the unique spanning necklace has mask zero. Only two single-bit detours are available from it, both changing the same bit. The 246 circuits supporting arbitrary subsequent bit requests are different circuits. At 43 every spanning mask allowed by the full parity constraints occurs, giving two possible full masks over each of the old 32. More generally the full closed-walk signature rank is \(\lfloor\sqrt{2n-1}\rfloor-2\) for every \(n\ge29\); a six-edge circuit supplies each new bit at its first possible order. The same six reflections applied to tetrahedral sums move an integer by exactly two. [Detours and fixed representatives](REROUTES.md) · [Hexagons, spanning paths and necklaces](CIRCUITS.md)

## How many five-site seeds explain six?

Every five-site seed has 32 labeled extensions by a sixth vertex. The unique minimum collection covering all **19 six-vertex path counts** consists of the transitive tournament, the one-blue nine, and the thirteen. All 56 isomorphism classes require six seeds. All 42 class links with a physical gain of two require seven, and every minimum seven includes the *other* nine, the three-blue class. This gives a difference in what the two torsion-labeled nines can predict. Allowing an arbitrary sixth point over the five-point subtournaments actually present in the invariant quintic model gives 55 of 56 classes; the missing 45-path class has a thirteen at each of its six deletions. [Minimum covers, marked flips and the two nines](SEEDS.md)

The exact integer inverse in Chan–Pak and unrestricted Pollock coverage remain open. The transfers above retain a prescribed mask, local change, or congruence class. The absolute lower height is an extra datum in both integer inverse problems.
