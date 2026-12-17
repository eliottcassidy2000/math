# The second Frobenius term changes the extreme Artin–Hasse channels at degree p²

The residue-block comparison below degree p² has an exact extension **at degree p²**. For every odd prime p, the newly extended block j=1 has two smallest relative Smith exponents `(-p, -(p-2))` and two largest `(p-2, p+1)`. The two end losses of the whole bank are p and p+1, respectively, each occurring once. At p=2 the extended block is the whole bank, with Smith list `(-2,-1,0,3)`. The second Frobenius term is included, not silently dropped.

## Named coordinates and source boundary

In the Artin–Hasse coordinate used in the [preceding comparison](https://github.com/eliottcassidy2000/absolute-shtuka/blob/bdf3f74adca331ae9e97c2dab55acf2144676ae5/sources/heraclitus-project03-artin-hasse-exceptional-block-extremes.md), with h=p−1, the substitution is
`L(z)=L₀(z)+z^(p²)/p² mod z^(p²+1)`, where `L₀=z(1+z^h/p)`.
Only the class 1 mod h grows from degree p²−1. It gains row r=p+1 in zero-based indexing of grades 1+rh, and the new term changes only (row p+1, column 0), by p^(-2). If A₀ is the L₀ matrix, A=A₀+p^(-2)E, and A⁻¹=A₀⁻¹−p^(-2)E, since E is the bottom-left matrix unit and A₀ is lower unitriangular. All other residue blocks remain exactly unchanged.

The pinned [reading edition](https://github.com/1337isnot1337/alpoge-lean-deobfuscated/blob/b6040c98eccabf26088d5d03974e504d9521325a/Guides/SkolemPositivity.md) maps `w525631` to `exists_class_form_of_repr`. In the [original Project 03 file](https://github.com/Deicyde/alpoge-dec14/blob/97456339/Arithmetic/project-03/src/P/M35734.lean#L78-L130), `w220495` applies the affine offset in the recurrence and `w423081` contracts equal powered roots. The integral comparison here is an independent refinement in the local test model, not a theorem asserted by those declarations. The newly pinned upstream revision advances the rational-abc guide’s weighted/Taylor source trace; that independent change does not supply integral Artin–Hasse transition data. Upstream reports entry checks for all 41 statements at this pin; this note does not repeat those builds or identify the unpublished absolute geometric definition.

## Valuation certificate, odd p

* Forward below the last row, all losses in the extended block are at most p−2 by the old j=1 result. In the last row, column 1 has grade p and shift p, so its coefficient is p^(-p). Column 0 has p^(-2); all other columns have shifts at most p−1. The unique largest loss is p (including p=3).
* For the forward two-minor, choose the last two rows and columns 1 and 2. The penultimate row, column 2 has grade 2p−1, shift p−2, and unit binomial coefficient. Its product with the last-row column 1 has valuation −(2p−2). The other summand has valuation at least −(2p−3). All two-minors have valuation at least −(2p−2), since a term can use the last row at most once.
* For the inverse, Lagrange inversion gives the L₀ entry at output grade t=m+kh as `(-1)^k p^(-k) (m/k!) ∏(t+i : 1≤i≤k−1)`. At t=p², column 0 has k=p+1; the product has valuation 1 and (p+1)! also valuation 1. Thus its loss is p+1 even after subtracting p^(-2). Column 1 there has k=p, m=p, and loss p. Column 2 has k=p−1, m=2p−1, and loss p−1. Later columns have loss at most p−2.
* Above that row, column 0 has loss at most p−1, and all other columns at most p−2. Indeed the only other possibly larger shift is k=p−1 at column 1 in the penultimate row, where m=p contributes a compensating factor. The inverse two-minor using the last two rows and columns 0 and 2 attains valuation −(2p−1): the penultimate row, column 2 has loss p−2 by the displayed product (its output grade is 1 mod p), and the competing product has loss at most 2p−2. No two-minor can have larger loss: if it uses last-row column 0, its partner avoids that column; otherwise its last-row loss is at most p and its partner at most p−1.

First and second determinantal divisors give the stated ordered factors. At p=2 the weighted-integer matrices give first and second minimum minor valuations (−2,−3) forward and (−3,−3) inverse; determinant 1 completes the four factors. This proof gives only the two extremal invariants on either end for odd p, not the full middle Smith list. For odd p the other blocks still have both end losses at most p−1.

## Integer replay

For p=2,3,5,7,11,13,17,19,23,29, form the (p+2)-square integer matrix
`B[r,c]=binom(1+c(p−1),r−c)+1_{r=p+1,c=0} p^(p−1)` for r≥c, zero otherwise. It is the diagonal conjugate of A that clears every grade weight. Invert B by forward substitution over the integers. In either B or its inverse, enumerate entries with weight adjustment c−r and two-minors with weight adjustment c1+c2−r1−r2; take the minimum valuations. These checks recover all formulas above, including the dyadic exception.
