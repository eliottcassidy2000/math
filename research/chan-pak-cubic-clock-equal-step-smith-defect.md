# Equal-step triple divisibility of cubic tournament clocks

An exact strengthening of the [projective root-phase law](https://github.com/eliottcassidy2000/math/blob/4f7b72463ee7b1121e0d88c276f4202d8c9ed320/research/chan-pak-tribonacci-return-projective-root-phases.md) and the [five-adic lift](https://github.com/eliottcassidy2000/math/blob/043f77ce2bed919333700d353eecbde17a3063ae/research/euler-chan-pak-uniform-return-five-adic-split.md). We compare three times of the *same* clock, not the three skew choices at the same time.

## A sharp bound for equally spaced times

Let p be an odd prime for which G(X)=X³−X²−X−1 is irreducible mod p. Write R=Z_p[X]/(G), with θ the class of X. Let x∈R have nonzero reduction and let ℓ:R→Z_p be a linear read with nonzero reduction. The three reads are ℓ(x), ℓ(λx), ℓ(λ²x), where λ=θ^d. Set h to the largest integer for which λ is scalar modulo p^h, assuming it is not exactly scalar. Choose a∈Z_p with λ=a+p^hβ. The normalized direction β mod p is nonscalar and hence generates F_(p³) over F_p. The three rows
```
ℓ, ℓ∘β, ℓ∘β²
```
are independent mod p: any nonzero linear combination would be ℓ composed with multiplication by a nonzero field element. In particular they give a unimodular change of basis over Z_p. Subtract a times the first row from the second, and replace the original third row by third −2a·second+a²·first. The resulting rows are ℓ, p^hℓ∘β, p^(2h)ℓ∘β². Thus the observation matrix has exact Smith factors 1,p^h,p^(2h). A primitive state cannot have all three reads divisible by p^(2h+1), and the exponent 2h is attained among primitive states by prescribing the normalized read vector (0,0,1). This attainment does not assert that a fixed clock's orbit reaches such a state. If λ is exactly scalar the three reads are one scalar multiple chain instead.

The same proof works in unramified degree n for n reads, provided the first nonscalar direction β generates the residue field. The lower-triangular row change is the binomial expansion of (λ−a)^j. In prime degree every nonscalar residue generates the field.

In particular, mod p an equally spaced triple of zero reads forces θ^d to be scalar. This works whether or not θ has maximal period and also in the cubic-coset case p≡1 mod 3. In the p≡2 mod 3 norm-one maximal-period case this forces d≡0 mod p²+p+1, so the projective zero line is progression-free in exponent coordinates. Pair phases behave oppositely: for any nonprojectively-trivial shift, the zero line and its shift are distinct and intersect once, hence in the full-projective orbit there is exactly one pair. The reason the pair never extends to a three-term progression is degree three, not sparsity.

## Exact five-adic counts for the uniform returns

Let k≥3, L=31·5^(k−1), and count starting s modulo L with all of f_s, f_(s+d), f_(s+2d) divisible by 5^k. For the two Paley-containing clocks, the count is 5 if L divides d and 0 otherwise. For the interval–interval clock it is:
```
15  if 31·5^(k−1) divides d;
10  if 31·5^(k−2) divides d but 31·5^(k−1) does not;
 0  otherwise.
```
The projective triple test forces 31|d. Write d=31e. The five simple base phases each occupy one u-residue modulo 5^(k−1), so their contribution is exactly as stated. The sixth base phase is dead for the Paley-containing clocks. At the interval–interval singular phase s=31, the earlier note's *five values* (2,0,4,4,0) give the quadratic **3u²+2 mod 5**, not 2u²+u+2. Its roots ±1 are simple. Apply its binomial lift argument with derivative 6u; this gives two distinct lifted residues modulo 5^(k−2), or ten on the common finer period. If 5^(k−2) does not divide e, then u,u+e,u+2e are distinct modulo 5^(k−2), so at most two can belong to that pair. Otherwise all ten contribute, independently of the finer last digit. The previous one-point density and branch count remain valid.

For reproducibility, the cubic seed states at s=2 are (81281,95481,190337), (82467,97335,193995), and (83673,99225,197721). Reduce each modulo 5^k, iterate (x,y,z)↦(y,z,x+y+z), and record the positions with x=0. Through k=5 an exhaustive shift comparison matches the displayed law, including the four nonzero intermediate strides modulo L at each k. These are divisibility constraints for a specified clock, not a theorem about prime Hamilton counts or a resolution of Chan–Pak.
