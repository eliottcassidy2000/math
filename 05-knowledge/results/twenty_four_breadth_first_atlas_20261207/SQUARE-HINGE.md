# The square hinge in 24: two actual +12 moves

The [2016-style spectrum question and recent primitive 24-window](../chanpak_primitive_selectors_path_mass_20261207/SELECTORS.md) place the marked parameter sums for \(t\) and \(7t\) on one rail: fixing \(t=m+n\), changing \(m-n\) from 1 to 7 changes the hypotenuse by 24. A separate [square reflection and rational Collatz/Keller branch](../triangular_29_16_prime_transport24_20261201/README.md) found the same integer as \(7^2-5^2\), but its transformations were different. Putting the two readings in the same Euclidean parameter coordinates gives a precise intermediary.

## 1. The unique positive square hinge

The only positive solutions of \(u^2-v^2=24\) are \((u,v)=(5,1),(7,5)\). Indeed \(u-v,u+v\) are positive even factors of 24; their distinct increasing choices are \(2,12\) and \(4,6\). Thus \(1,25,49\) is the unique increasing positive three-square progression with spacing 24, and its middle square is 25, not 24.

For every odd \(t>7\) coprime to 35, take \(\delta=m-n\in\{1,5,7\}\) and \((m,n)=((t+\delta)/2,(t-\delta)/2)\). These are positive coprime opposite-parity parameters, so the three triples are primitive:
\[
 \left(t\delta,\frac{t^2-\delta^2}{2},\frac{t^2+\delta^2}{2}\right).
\]
Hence the odd legs are \(t,5t,7t\), the even legs go down by 12 twice, and the hypotenuses are
\[
            C_1,\ C_1+12,\ C_1+24,\qquad C_1=(t^2+1)/2.
\]
This route changes the actual parameter difference, not the binary address within a fixed one-apex source. The [older obstruction](../chanpak_primitive_selectors_path_mass_20261207/24-WINDOW.md) excludes bounded edits on that specific middle gap; it is not an impossibility for other tournaments or either +12 step.

A nearby inverse check helps separate the meanings of a fixed square gap and a fixed triangle leg. A right triangle with even leg 24 satisfies \((c-a)(c+a)=576\); equivalently \(((c-a)/2)((c+a)/2)=144\). Its seven positive triples are \((7,24,25),(10,24,26),(18,24,30),(24,32,40),(24,45,51),(24,70,74),(24,143,145)\), written with the smaller leg first. **Exactly two are primitive**: the familiar \(7,24,25\) and \(24,143,145\), corresponding to coprime Euclid factor pairs \(3\cdot4\) and \(1\cdot12\). This second branch is easily lost by considering only consecutive parameters. The doubled \(5,12,13\) and the primitive \(7,24,25\) from the [earlier 24:13 archive](../marked_24_13_descent_wheel_20261116/ARCHIVE.md) are genuinely different members of the fixed-leg family.

## 2. Two literal tournament witnesses

The row masks below use zero-based labels: bit \(j\) in row \(i\) means \(i\to j\). The arrows shown are **arc reversals in the same graph order**, first on the left named unordered pair, then on the right one. The arcs are disjoint in both examples.

| Common \(t\) | Primitive triples for \(\delta=1,5,7\) | First tournament rows | Flips | Counts |
|---|---|---|---|---|
| 9 | \((9,40,41),(45,28,53),(63,16,65)\) | \([118,64,2,87,38,14,52]\) | \(\{0,4\},\{3,6\}\) | \(41\to53\to65\) |
| 29 | \((29,420,421),(145,408,433),(203,396,445)\) | \([230,248,114,21,65,88,136,60]\) | \(\{0,7\},\{2,5\}\) | \(421\to433\to445\) |

All six boards are strongly connected. At \(t=29\) the three leg counts \(29,145,203\) are also physical: a literal count-29 core has rows \([46,28,56,16,33,10]\); ordinal join with the count-5 core \([6,12,8,1]\) gives 145, and the independent strong count-203 core is \([150,252,152,241,224,197,5,64]\). Thus the full prime / fivefold / sevenfold rail is actually attained at this parameter, as well as the two physical changes between its three hypotenuses.

The two flips always commute as edits of the arrow set. Their *observable path increments* do not commute: reversing the second arc first gives middle heights 55 and 449, respectively. In particular the count squares have mixed differences \(-2\) and \(-16\). Each path of two edits reaches the same upper board; “same edits commute” must not be mistaken for “a fixed increment commutes across contexts.” The latter is exactly the confusion that [the marked 24:13 search](../marked_24_13_descent_wheel_20261116/ARCHIVE.md) tried to avoid. The old prime-reflection proof \((7^2-x)\mapsto(x-24)\) is yet another map, with a quotient return modulo 24, not a repeatable Hamiltonian-path move.

The complete certificate is direct subset path counting on these small explicit masks; there is no search-size or optimality claim. The reproducible witness search suggests a narrower open task than building a universal +24 switch: construct a two-move word whose middle source remains on the **absolute** \(\delta=5\) rail while \(t\) varies unboundedly. These two examples do not assert that such a repeating family exists or solve Chan–Pak.
