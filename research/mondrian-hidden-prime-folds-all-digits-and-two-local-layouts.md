# The two Mondrian prime folds persist at every digit

Use the [42-piece Jacobian and exact fold coefficients](https://github.com/eliottcassidy2000/each-problem/blob/cbcf04b1ac695dec19db0eea7eab3d0245b88cca/mondrian/forty-two-piece-jacobian-index-and-hidden-prime-folds.md). Fix all 40 independent tangential area readings at baseline. In the seam ball congruent to the published layout modulo p, for either hidden prime p=428251 or 807187, the remaining normalized area read is analytically equivalent over Z_p to **one translated square with a unit coefficient**. This counts all higher digit lifts of the fixed tangential slice, not just the first quadratic residue.

## Normalize the fixed slice

Write the 41 polynomial area changes as F(x), for seam displacement x, and F(0)=0. Let J be the derivative and v,z the right/left kernel representatives modulo p from the earlier note, with v's last coordinate exactly 1. Choose 40 output coordinates forming independent rows mod p; the restriction of their derivative to the first 40 input coordinates is an isomorphism, since the right kernel's last coordinate is nonzero. For a fixed t=x_last/p in Z_p, write x=p(tv+w), where w has last coordinate zero. The fixed tangential equations are F_T(p(tv+w))/p=0. Their reduction is the invertible derivative on w, as J_T v≡0. Solving by contraction (invert that derivative, then the remaining dependence on w is p-divisible) gives a unique restricted analytic w(t)≡0 mod p for every t∈Z_p. Conversely this parametrizes the entire fixed slice in the congruence ball. The solution has the same coefficientwise congruence w(t)≡0 via the contraction in the restricted power-series ring.

The normal coordinate φ(t)=zᵀ F(x(t))/p² is analytic and satisfies φ(t)≡a t+b t² coefficientwise mod p; terms from w do not alter it since zᵀJ≡0. As in the earlier certificate, both b and a are units for these two primes. Hensel applied to φ' gives its unique critical mark t_c≡−a/(2b) mod p. Set c=φ(t_c). Division at the critical mark yields φ(t)−c=(t−t_c)²u(t), with u(t)≡b coefficientwise. The square root of u(t)/b congruent to 1 exists analytically by Hensel. Then ψ(t)=(t−t_c)√(u(t)/b) has reduction t−t_c and derivative a unit everywhere. It bijects Z_p and each residue quotient by Hensel or the same contraction argument. Hence φ=c+bψ², with the base b chosen as its stated nonzero integer representative.

## Exact finite and infinite consequences

For precision r in the **normalized** normal coordinate, write y=(target−c)/b. If y=0 mod p^r, there are p^floor(r/2) parameters t mod p^r. If v_p(y)=2j<r and the residual unit is a square mod p, there are exactly 2p^j. Otherwise there are no parameters. Thus the image has
  1 + (p−1)/2 · Σ_(0≤2j<r) p^(r−2j−1)
residues, of limiting density p/[2(p+1)], not a new half-choice independently at every digit. To count actual seam residue classes on this slice, use x=p(tv+w(t)) modulo p^(r+1); t remains a faithful parameter. The normal read itself is an area change divided by p². Tangential readings here are fixed exactly in Z_p, not merely through an earlier cutoff.

The critical residues from the published coefficients, and the second solution at normal target zero, are:
| p | t_c mod p | c mod p | second t mod p at target zero | b square class |
|---:|---:|---:|---:|:---|
| 428251 | 136337 | 82388 | 272674 | nonsquare |
| 807187 | 313189 | 751940 | 626378 | square |

At the original area target the reductions t=0 and t=−a/b are distinct simple roots of φ. Consequently there are **exactly two p-adic seam solutions** in the original congruence ball at each of the two primes: the published layout and one genuinely different local branch. With the tangential slice marked, CRT combines branch choices independently in finite congruence data; it does not produce four positive rational layouts. The [real uniqueness theorem](https://github.com/eliottcassidy2000/math/blob/2eed4d4181a680e54ddd4390b7e21829d2680a89/research/mondrian-fixed-seam-uniqueness-and-complexity.md) for the prescribed seam geometry still applies to positive real layouts. Thus the second branch is not a second tiling of the square in that real chamber.

This is a useful contrast with the [Beal node survival images](https://github.com/eliottcassidy2000/math/blob/24c10d4e6324d815279e4c76c49c352ad7b6c460/research/beal-node-survival-images-and-fiber-multiplicity.md): a coarse double mark can hide a genuinely lifting branch here, not just a singular report with no rational branch. The calculation concerns local area equations, not discrete seam search, SAT, or RH.
