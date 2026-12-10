# The regular seven-vertex path-cover invariance holds at every order

[Euler's five-cycle/triangle trade](https://app.slack.com/archives/C0CR5PHT4LR/p1796880602182689) proves that the two-path-cover count is 819 on every regular seven-vertex tournament. In fact **every cover count with at least two paths is then invariant**. In order nine the cover spectrum has only two variable coordinates, and the changes in the two- and three-cover readings satisfy an exact 3:1 law.

For a tournament T let c_j(T) count covers of its vertices by j unordered nonempty directed paths. In particular c_1 is its Hamiltonian-path count. The polynomial
```
F_T(k)=sum_j c_j (k falling j)
```
counts k ordered path slots, allowing empty slots. It multiplies under the ordered sum of tournaments: split the path in each slot into its first-block and second-block portions, and concatenate independently on reconstruction. This is the all-orders version of the [two multiplicative path reads](https://github.com/eliottcassidy2000/math/commit/ba50b8f985292d4fd3d140f40a0f25fe359f2fbf).

## The all-slot odd-cycle expansion

Apply the [Rédei–Berge odd-cycle expansion](https://www.cip.ifi.lmu.de/~grinberg/algebra/redeiberge.pdf) to the subtournament assigned to each slot, including the empty one. A packing of m disjoint directed odd cycles can be placed in slots by treating each contracted cycle as one indivisible labeled unit, along with every uncovered vertex. If the cycles have lengths l_i and T has n vertices, there are u=n-sum_i(l_i-1) units. This packing contributes exactly 2^m k^u. The factor 2 per cycle is the Hamiltonian expansion weight, independent of the slot that receives it. Summing gives the full polynomial in the ordinary power basis.

The first three terms are
```
k^n + 2C3 k^(n-2) + 2(C5+2D33) k^(n-4).
```
Here C_l counts directed l-cycles and D33 counts unordered disjoint triangle pairs. Regularity fixes C3 and, by Euler's skew-moment argument, C5+2D33. (Both equalities compare tournaments of the same order.) So the difference of two regular path-slot polynomials has degree at most n-6, and all its powers have parity n. Changing from ordinary powers to the falling factorial basis shows that c_j is invariant for j>n-6. For odd n>=9, the next two possibly variable cover counts obey
```
Delta c_(n-7) = binomial(n-6,2) * Delta c_(n-6).
```
Indeed there is no ordinary-power term of degree n-7, and the coefficient of k falling (n-7) in k^(n-6) is binomial(n-6,2).

## Orders seven and nine

At seven vertices C3=14 and C5+2D33=56. The formula from all possible contracted sizes is
```
F_T(k) = k^7 + 28k^5 + 112k^3 + (H(T)-141)k.
```
Thus the exact unordered list c_2,...,c_7 is
```
819, 1113, 630, 168, 21, 1.
```
Only the Hamiltonian slot can vary. In particular any substitution using two or more nonempty path covers of a regular 7-block reads the same inventory; its variability is concentrated in the Hamiltonian count.

At nine vertices the difference between two regular charts takes the form
```
Delta F(k) = Delta c_3 * k^3 + (Delta H-Delta c_3)*k,
Delta c_2 = 3 Delta c_3.
```
All c_j for j>=4 remain fixed. The new spectral variable is thus a weighted mixture of seven-cycles, a disjoint 3+5, and three disjoint triangles (the packings reducing total contracted size by six), not separate instability in every path-cover slot.

This is a concrete Chan–Pak dictionary for regular block substitution. It does not settle eventual realization of all odd Hamiltonian counts.
